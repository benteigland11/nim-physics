## Cycle 277 body, displacement, sealed-component, wall and cost probes.
import std/[math, strformat, os, times]
import cycle277_free_surface_lib
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib
import cg/universal_rigid_face_coupling_nim/src/rigid_face_coupling_lib
import cg/universal_union_find_nim/src/union_find_lib
import cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib

proc fe(x: float64): string = &"{x:.3e}"

proc pool[T](n: int; depth: float64; bx, bz, bw, bh, ratio: float64; displace=2; ny=1): Sim[T] =
  let h = 1.0/float64(n)
  result = newSim[T](n,ny,n,h)
  result.bodyOn = true
  result.bx = T(bx); result.bz = T(bz)
  result.bw = T(bw); result.bh = T(bh)
  result.ratio = T(ratio)
  result.displace = displace
  result.predictor = 2
  result.rasterBody(true)
  var eta = newSeq[float64](n*ny)
  for i in 0 ..< eta.len: eta[i] = depth
  result.fillHeight(eta)
  result.classify()

proc outerLevel[T](s: Sim[T]): float64 =
  var cnt = 0
  for i in 0 ..< s.n[0]:
    let x = (float64(i)+0.5)*float64(s.h)
    if abs(x-float64(s.bx)) > 0.5*float64(s.bw)+float64(s.h):
      result += s.depth(i)
      inc cnt
  if cnt > 0: result /= float64(cnt)

proc marineSub[T](s: Sim[T]; level: float64): float64 =
  let hull = makeBoxHull[T](T(0.5)*s.bw, T(0.5)*s.bh, T(0.5)*T(s.n[1])*s.h)
  var scratch = new MarineScratch[T]
  # Use local y as the marine vertical axis; z dimensions only set volume because the box spans it.
  let vol = float64(hullVolumeAndCentroid(hull).volume)
  discard vol
  let props = computeSubmergedProps(hull, marQuatIdentity[T](), marVec3(T(0),s.bz,T(0)),
                                    marVec3(T(0),T(1),T(0)), T(level), scratch[])
  float64(props.volume)

proc pockets[T](s: Sim[T]; level: float64): float64 =
  ## Missing liquid volume at least one full cell below the reference level.
  for k in 0 ..< s.n[2]:
    if float64(k+1)*float64(s.h) <= level-float64(s.h):
      for j in 0 ..< s.n[1]:
        for i in 0 ..< s.n[0]:
          let c=s.ci(i,j,k)
          if s.solid[c] == 0:
            result += (1.0-float64(s.C[c]))

proc staticForce[T](n: int; ratio, frac: float64; corr: int) =
  let depth=0.53
  let bw=0.25
  let bh=0.25
  let bz=depth-frac*bh+0.5*bh
  let s=pool[T](n,depth,0.5,bz,bw,bh,ratio)
  s.fixedBody=true
  s.bodyCorr=corr
  s.project(T(0.005))
  let level=s.outerLevel
  let jp=s.bc.gatherWrench(s.p)
  let vol=bw*bh*float64(s.h)
  let analytic=marineSub[T](s,level)
  var correction=0.0
  for cf in s.bc.faces:
    if cf.axis==2:
      correction += -9.81*(0.5*float64(cf.sign)*float64(s.h))*float64(s.h)^2*float64(cf.sign)
  var voxel=0.0
  for c in 0 ..< s.C.len:
    if s.solid[c]==2:
      let k=s.co(c)[2]
      voxel += clamp((level-float64(k)*float64(s.h))/float64(s.h),0.0,1.0)*float64(s.h)^3
  # free body, same geometry, first projection: infer added mass from acceleration
  let f=pool[T](n,depth,0.5,bz,bw,bh,ratio)
  f.bodyCorr=corr
  let dt=T(0.005)
  f.bv[2] = -f.g*dt
  f.project(dt)
  let acc=float64(f.bv[2])/float64(dt)
  let mass=ratio*vol
  let force=(float64(jp[2])+(if corr==1: correction else: 0.0))
  let net=force-mass*9.81
  var added=NaN
  if abs(acc)>1e-6: added=(net/acc-mass)/vol

  echo &"buoyancy T={$T} n={n} ratio={ratio:.2f} frac={frac:.2f} corr={corr} rawForce/rho_gV={float64(jp[2])/(9.81*vol):.4f} faceForce/rho_gV={(float64(jp[2])+correction)/(9.81*vol):.4f} analytic={analytic/vol:.4f} voxel={voxel/vol:.4f} freeAcc/g={acc/9.81:.4f} Ca={added:.4f} div={fe(f.projDiv)}"

proc dynamicBody[T](ratio: float64; corr, predictor: int; drop=false; duration=3.0; n=16) =
  let start=epochTime()
  let depth=0.53
  let bw=0.25
  let bh=0.25
  var z=depth + 0.5*bh - min(ratio,1.0)*bh
  if drop: z=depth+0.5*bh+0.12
  elif ratio >= 1: z=0.35
  else: z += 0.5/float64(n) # small initial displacement
  let s=pool[T](n,depth,0.5,z,bw,bh,ratio)
  s.bodyCorr=corr
  s.predictor=predictor
  let v0=s.totalVolume
  var verr=0.0
  var sumF, sumZ, lateMin, lateMax=0.0
  lateMin=Inf; lateMax= -Inf
  var cnt=0
  var maxPocket=0.0
  var failed=false
  var crossings: seq[float64]
  var prev=0.0
  var prevT=0.0
  var contact= -1.0
  var fallErr=0.0
  let initialLevel=depth
  try:
    while s.t < duration-1e-12:
      let dt=s.chooseDt(duration-s.t,0.005)
      s.step(dt)
      let level=s.outerLevel
      let fr=marineSub[T](s,level)/(bw*bh*float64(s.h))
      verr=max(verr,abs(s.totalVolume-v0)/v0)
      maxPocket=max(maxPocket,s.pockets(level))
      if drop:
        let bottom=float64(s.bz)-0.5*bh
        if bottom > level+float64(s.h):
          let expected= -9.81*s.t
          fallErr=max(fallErr,abs(float64(s.bv[2])-expected)/max(abs(expected),1e-30))
        elif contact<0: contact=s.t
      let dev=fr-ratio
      if not drop and ratio<1:
        if s.steps>1 and ((prev>0 and dev<=0) or (prev<0 and dev>=0)):
          crossings.add(prevT+(s.t-prevT)*prev/(prev-dev))
      prev=dev; prevT=s.t
      if s.t >= 0.5*duration:
        sumF += fr; sumZ += float64(s.bz); inc cnt
        lateMin=min(lateMin,float64(s.bz)); lateMax=max(lateMax,float64(s.bz))
      if s.maxSpeed != s.maxSpeed or float64(s.bz) != float64(s.bz):
        raise newException(ValueError,"non-finite")
  except ValueError as e:
    echo "body error: ", e.msg
    failed=true
  var period=NaN
  if crossings.len>=3:
    period=2*(crossings[2]-crossings[0])/2
  let h=float64(s.h)
  let level=s.outerLevel
  let fr=marineSub[T](s,level)/(bw*bh*h)
  let pen=max(0.0,max(-(float64(s.bz)-0.5*bh),max(float64(s.bz)+0.5*bh-1.0,max(-(float64(s.bx)-0.5*bw),float64(s.bx)+0.5*bw-1.0))))
  echo &"body T={$T} ratio={ratio:.2f} corr={corr} pred={predictor} drop={drop} failed={failed} meanFrac={sumF/float64(max(cnt,1)):.4f} finalFrac={fr:.4f} z={float64(s.bz):.4f} lateRange/h={(lateMax-lateMin)/h:.4f} vz={float64(s.bv[2]):.4f} period={period:.4f} cross={crossings.len} levelRise/h={(level-initialLevel)/h:.4f} maxPocketCells={maxPocket:.4f} volErr={fe(verr)} wallHits={s.wallHits} pen/h={fe(pen/h)} fallErr={fe(fallErr)} div={fe(s.projDiv)} time={epochTime()-start:.2f}s"

proc displacement[T](strategy: int; submerged: bool; direction: int) =
  let n=16
  let h=1.0/float64(n)
  let depth=0.6
  let z0=(if submerged: 0.25 else: 0.6)
  let s=pool[T](n,depth,0.5,z0,0.25,0.25,0.5,strategy)
  s.kinematic=true
  let v0=s.totalVolume
  if direction==0: s.bv[0]=T(0.5)
  elif direction==1: s.bv[2]=T(0.5)
  else: s.bv[2]=T(-0.5)
  var rasterPocket=0.0
  var maxPocket=0.0
  var verr=0.0
  var failed=false
  try:
    for step in 0 ..< 40:
      # isolate the rasterisation step from the subsequent fluid transport for diagnostics
      s.bx += s.bv[0]*T(0.005)
      s.bz += s.bv[2]*T(0.005)
      s.rasterBody()
      rasterPocket=max(rasterPocket,s.pockets(depth))
      s.classify()
      if s.advect:
        s.extrapolate()
        s.advectVel(T(0.005))
      s.project(T(0.005))
      s.extrapolate()
      s.transport(T(0.005))
      s.classify()
      maxPocket=max(maxPocket,s.pockets(depth))
      verr=max(verr,abs(s.totalVolume-v0)/v0)
  except ValueError as e:
    echo "displacement error: ",e.msg
    failed=true
  var solidLiquid=0.0
  for c in 0 ..< s.C.len:
    if s.solid[c]!=0: solidLiquid += float64(s.C[c])
  echo &"displacement T={$T} strategy={strategy} submerged={submerged} dir={direction} failed={failed} rasterPocketCells={rasterPocket:.4f} maxPocketCells={maxPocket:.4f} endPocketCells={s.pockets(depth):.4f} solidLiquid={fe(solidLiquid)} volErr={fe(verr)} div={fe(s.projDiv)} levelEnd={s.outerLevel:.5f} x={float64(s.bx):.4f} z={float64(s.bz):.4f}"
  discard h

proc extreme[T](fill: float64) =
  let s=newSim[T](8,8,8,0.125)
  let target=fill*float64(s.C.len)
  var remaining=target
  # fill from bottom, layer by layer
  for k in 0 ..< 8:
    let layer=clamp(remaining,0.0,64.0)
    for j in 0 ..< 8:
      for i in 0 ..< 8:
        s.C[s.ci(i,j,k)]=T(layer/64.0)
    remaining -= layer
  let v0=s.totalVolume
  var failed=false
  var msg="-"
  try:
    for st in 0 ..< 20: s.step(T(0.005))
  except ValueError as e:
    failed=true; msg=e.msg
  var finite=true
  var lo=Inf
  var hi= -Inf
  for c in s.C:
    if c != c: finite=false
    lo=min(lo,float64(c)); hi=max(hi,float64(c))
  let rel=(if v0>0: abs(s.totalVolume-v0)/v0 else: abs(s.totalVolume))
  echo &"extreme T={$T} fill={fill:.4f} failed={failed} msg={msg} finite={finite} sealed={s.sealed} volErr={fe(rel)} bounds=[{lo:.5g},{hi:.5g}] speed={fe(s.maxSpeed)} div={fe(s.projDiv)} cg={s.iters}"

proc sealedTest[T]() =
  # left columns 0..3: closed box containing liquid; column 4 fixed wall; right: open pool
  let s=newSim[T](12,1,10,0.1)
  for k in 0 ..< 10: s.solid[s.ci(4,0,k)]=1
  for i in 0 ..< 4:
    s.solid[s.ci(i,0,5)]=1
    for k in 0 ..< 5: s.C[s.ci(i,0,k)]=T(1)
  var eta=newSeq[float64](12)
  for i in 5 ..< 12: eta[i]=0.43
  s.fillHeight(eta)
  for i in 0 ..< 4:
    for k in 0 ..< 5: s.C[s.ci(i,0,k)] = T(1)
  s.classify()
  discard s.components()
  # Add a symmetric perturbation? Use gravity only; compare existing solver with component penalty.
  let dt=T(0.01)
  # impose an incompatible-free initial velocity circulation in sealed region
  for k in 0 ..< 5:
    for i in 1 ..< 4:
      s.u[0][s.lf(s.ci(i,0,k),0)] = T(0.1*float64(k-2))
  # Save initial state by running existing CG on a directly constructed RHS.
  s.classify()
  for (a,f,lo,hi) in s.faces:
    if a==2 and (s.mask[lo]==cellFluid or s.mask[hi]==cellFluid) and s.mask[lo]!=cellSolid and s.mask[hi]!=cellSolid:
      s.u[a][f] -= s.g*dt
  divergenceMac(s.d,s.h,s.u[0],s.u[1],s.u[2],s.dv)
  var rhs=newSeq[T](s.C.len)
  for c in 0 ..< s.C.len:
    if s.mask[c]==cellFluid: rhs[c]= -s.h*s.h/dt*s.dv[c]
  var p=newSeq[T](s.C.len)
  let tol=(when T is float32: T(1e-5) else: T(1e-10))
  let old=cgSolve(s.d,s.mask,rhs,p,tol,500,s.sc)
  var uu=s.u
  subtractGradientMac(s.d,s.mask,s.h,dt,p,uu[0],uu[1],uu[2])
  let oldDiv=maxAbsDivergence(s.d,s.mask,s.h,uu[0],uu[1],uu[2])

  # Apply component-wise penalty through the existing cgSolveOp hook.
  var rhs2=rhs
  for q in 0 ..< s.op.sealedCount.len:
    var sum=T(0)
    for c in 0 ..< rhs2.len:
      if s.op.sealedLabel[c]==int32(q): sum += rhs2[c]
    let m=sum/T(s.op.sealedCount[q])
    for c in 0 ..< rhs2.len:
      if s.op.sealedLabel[c]==int32(q): rhs2[c] -= m
  var p2=newSeq[T](s.C.len)
  let fixed=cgSolveOp(s.d,s.mask,rhs2,p2,tol,500,s.sc,s.op)
  var u2=s.u
  subtractGradientMac(s.d,s.mask,s.h,dt,p2,u2[0],u2[1],u2[2])
  let newDiv=maxAbsDivergence(s.d,s.mask,s.h,u2[0],u2[1],u2[2])
  echo &"sealed T={$T} components={s.sealed} existing: iters={old.iterations} residual={fe(float64(old.relResidual))} div={fe(float64(oldDiv))} | component penalty: iters={fixed.iterations} residual={fe(float64(fixed.relResidual))} div={fe(float64(newDiv))}"

  # Incompatible sealed component: remove one unit? prescribe an outward disturbance by
  # changing gravity is compatible; inject a source through nonzero body motion is not needed.
  var incompatible=rhs
  incompatible[s.ci(0,0,0)] += T(0.1)
  var p3=newSeq[T](s.C.len)
  let bad=cgSolve(s.d,s.mask,incompatible,p3,tol,500,s.sc)
  var u3=newSeq[T](s.C.len)
  applyPoisson(s.d,s.mask,p3,u3)
  var rr=0.0
  for c in 0 ..< s.C.len:
    if s.mask[c]==cellFluid: rr=max(rr,abs(float64(u3[c]-incompatible[c])))
  echo &"sealed-incompatible T={$T} existing iters={bad.iterations} residual={fe(float64(bad.relResidual))} maxLinearResidual={fe(rr)}"

proc wallTest[T](nLayers: int) =
  let n=16
  let s=pool[T](n,0.4,0.7,0.4,0.25,0.25,0.5)
  s.bv[0]=T(5)
  let v0=s.totalVolume
  var failed=false
  var maxPen=0.0
  try:
    for st in 0 ..< nLayers:
      s.step(s.chooseDt(0.005,0.005))
      maxPen=max(maxPen,float64(s.bx)+0.125-1.0)
      maxPen=max(maxPen, -(float64(s.bz)-0.125))
  except ValueError as e:
    echo "wall error: ",e.msg
    failed=true
  echo &"wall T={$T} failed={failed} x={float64(s.bx):.5f} z={float64(s.bz):.5f} vx={float64(s.bv[0]):.4f} hits={s.wallHits} penetration/h={fe(maxPen/float64(s.h))} volErr={fe(abs(s.totalVolume-v0)/v0)}"

proc cost[T](n: int) =
  let h=1.0/float64(n)
  let s=newSim[T](n,n,n,h)
  var eta=newSeq[float64](n*n)
  for j in 0 ..< n:
    for i in 0 ..< n:
      eta[j*n+i]=0.45+0.03*cos(PI*(float64(i)+0.5)/float64(n))
  s.fillHeight(eta)
  s.step(T(0.005))
  s.step(T(0.005))
  let a0=getOccupiedMem()
  let start=epochTime()
  let it0=s.iters
  var active=0
  for st in 0 ..< 10:
    s.step(T(0.005))
  let elapsed=epochTime()-start
  let a1=getOccupiedMem()
  for m in s.mask:
    if m==cellFluid: inc active
  let total0=getTotalMem()
  echo &"cost T={$T} grid={n}^3 active={active} ms/step={elapsed*100:.3f} cg={float64(s.iters-it0)/10:.1f} occupiedDelta={a1-a0} totalMem={total0} div={fe(s.projDiv)}"

proc refined[T](n: int; ratio: float64; corr, strategy: int) =
  let h=1.0/float64(n)
  let depth=0.53
  let bw=0.25
  let bh=0.25
  var z=depth+0.5*bh-min(ratio,1.0)*bh
  if ratio>=1: z=0.35
  else: z += 0.5*h
  let s=pool[T](n,depth,0.5,z,bw,bh,ratio,strategy)
  s.bodyCorr=corr
  s.predictor=2
  let v0=s.totalVolume
  var sumF=0.0
  var cnt=0
  var lo=Inf
  var hi= -Inf
  var maxPocket=0.0
  var verr=0.0
  var failed=false
  var crossings: seq[float64]
  var prev=float64(s.bz)-(depth+0.5*bh-min(ratio,1.0)*bh)
  var prevT=0.0
  let duration=3.0
  try:
    while s.t<duration-1e-12:
      s.step(s.chooseDt(duration-s.t,0.005))
      let level=s.outerLevel
      let fr=s.marineSub(level)/(bw*bh*h)
      verr=max(verr,abs(s.totalVolume-v0)/v0)
      maxPocket=max(maxPocket,s.pockets(level))
      let dev=float64(s.bz)-(level+0.5*bh-ratio*bh)
      if ratio<1 and ((prev>0 and dev<=0) or (prev<0 and dev>=0)):
        crossings.add(prevT+(s.t-prevT)*prev/(prev-dev))
      prev=dev; prevT=s.t
      if s.t>=0.5*duration:
        sumF += fr; inc cnt
        lo=min(lo,float64(s.bz)); hi=max(hi,float64(s.bz))
  except ValueError as e:
    echo "refined error: ",e.msg
    failed=true
  var period=NaN
  if crossings.len>=3: period=crossings[2]-crossings[0]
  let level=s.outerLevel
  let fr=s.marineSub(level)/(bw*bh*h)
  echo &"refined T={$T} n={n} ratio={ratio:.2f} corr={corr} strategy={strategy} failed={failed} meanFrac={sumF/float64(max(cnt,1)):.4f} finalFrac={fr:.4f} lateRange/h={(hi-lo)/h:.4f} z={float64(s.bz):.4f} period={period:.4f} cross={crossings.len} maxPocketCells={maxPocket:.4f} ledgerCells={float64(s.ledger):.4f} volErr={fe(verr)} levelRise/h={(level-depth)/h:.4f} expectedRise/h={fr*bw/(1.0-bw)/h:.4f}"

proc dropTrace[T](predictor: int) =
  let n=16
  let depth=0.53
  let s=pool[T](n,depth,0.5,depth+0.125+0.12,0.25,0.25,0.5,3)
  s.predictor=predictor
  s.bodyCorr=1
  let v0=s.totalVolume
  var maxErr=0.0
  var firstContact= -1.0
  var firstVoxel= -1.0
  for st in 0 ..< 80:
    s.step(T(0.005))
    let bottom=float64(s.bz)-0.125
    if s.bc.faces.len>0 and firstVoxel<0: firstVoxel=s.t
    if bottom<=depth and firstContact<0: firstContact=s.t
    if firstVoxel<0 and firstContact<0:
      maxErr=max(maxErr,abs(float64(s.bv[2])+9.81*s.t)/(9.81*s.t))
    if st<5 or st mod 10 == 9:
      echo &"drop T={$T} pred={predictor} t={s.t:.3f} bottom={bottom:.4f} x={float64(s.bx):.4f} vz={float64(s.bv[2]):.4f} freeFall={-9.81*s.t:.4f} faces={s.bc.faces.len} level={s.outerLevel:.4f}"
  echo &"drop-summary T={$T} pred={predictor} preContactRelErr={fe(maxErr)} firstCoupledFace={firstVoxel:.3f} geometricContact={firstContact:.3f} volErr={fe(abs(s.totalVolume-v0)/v0)}"

proc crate[T](dam: bool) =
  let n=8
  let a=0.25
  let h=a/float64(n)
  let s=newSim[T](6*n,1,3*n,h)
  s.bodyOn=true
  s.bw=T(0.125); s.bh=T(0.125)
  s.ratio=T(0.5)
  s.bx=T(0.75)
  s.displace=3
  s.bodyCorr=1
  s.predictor=2
  if dam:
    s.bz=T(0.0625+0.03125)
  else:
    s.bz=T(0.125)
  s.rasterBody(true)
  for k in 0 ..< s.n[2]:
    for i in 0 ..< s.n[0]:
      let c=s.ci(i,0,k)
      if s.solid[c]!=0: continue
      let level=(if dam: (if i<n: 2*a else: 0.0625) else: 0.125)
      s.C[c]=T(clamp((level-float64(k)*h)/h,0.0,1.0))
  let v0=s.totalVolume
  var failed=false
  try:
    while s.t<0.35-1e-12:
      s.step(s.chooseDt(0.35-s.t,0.005))
  except ValueError as e:
    echo "crate error: ",e.msg
    failed=true
  echo &"crate T={$T} dam={dam} failed={failed} dx/h={(float64(s.bx)-0.75)/h:.4f} vx={float64(s.bv[0]):.4f} z={float64(s.bz):.4f} volErr={fe(abs(s.totalVolume-v0)/v0)}"

proc run[T](which: string) =
  case which
  of "refined":
    for corr in [1,2]:
      for ratio in [0.25,0.5,0.75,2.0]:
        refined[T](16,ratio,corr,3)
    for ratio in [0.25,0.5,0.75,2.0]:
      refined[T](32,ratio,2,3)
  of "drop":
    for pr in [0,1,2]:
      dropTrace[T](pr)
    crate[T](false)
    crate[T](true)
  of "static":
    for n in [16,32]:
      for corr in [0,1]:
        for (ratio,frac) in [(0.25,0.25),(0.5,0.5),(0.75,0.75),(2.0,1.0)]:
          staticForce[T](n,ratio,frac,corr)
  of "dynamic":
    for corr in [0,1]:
      for ratio in [0.25,0.5,0.75,2.0]:
        dynamicBody[T](ratio,corr,2)
  of "predictor":
    for pr in [0,1,2]:
      dynamicBody[T](0.05,1,pr,false,1.5)
      dynamicBody[T](0.5,1,pr,true,1.5)
    dynamicBody[T](0.25,1,2,true,2.0)
  of "displacement":
    for strategy in 0..3:
      for submerged in [false,true]:
        for dir in 0..2:
          displacement[T](strategy,submerged,dir)
  of "edge":
    for fill in [0.0,0.0001,0.5,0.98,1.0]:
      extreme[T](fill)
    sealedTest[T]()
    wallTest[T](100)
  of "cost":
    for n in [16,24,32]:
      cost[T](n)
  else:
    raise newException(ValueError,"unknown test")

when isMainModule:
  let which=if paramCount()>0: paramStr(1) else: "edge"
  let prec=if paramCount()>1: paramStr(2) else: "both"
  if prec in ["both","64"]: run[float64](which)
  if prec in ["both","32"]: run[float32](which)
