## Cycle 277 additional checks: f32 divergence spike, gravity is along -z in this prototype.
import std/[math, strformat, times, os]
import cycle277_free_surface_lib
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib
import cg/universal_rigid_face_coupling_nim/src/rigid_face_coupling_lib

proc diagDam[T](threshold: T; cold: bool) =
  let n=16
  let a=0.25
  let h=a/float64(n)
  let s=newSim[T](6*n,1,3*n,h)
  s.threshold=threshold
  for k in 0 ..< 2*n:
    for i in 0 ..< n: s.C[s.ci(i,0,k)]=T(1)
  let v0=s.volume
  let finish=3.0/sqrt(2*9.81/a)
  var spikes=0
  var worst=0.0
  var sealedSteps=0
  for mark in [1.0,1.4142135623730951,2.0,2.8284271247461903,3.0]:
   let stop=mark/sqrt(2*9.81/a)
   while s.t<stop-1e-12:
     if cold:
       for c in 0 ..< s.p.len: s.p[c]=T(0)
     s.projDiv=0
     s.step(s.chooseDt(stop-s.t,0.01))
     if s.sealed>0: inc sealedSteps
     worst=max(worst,s.projDiv)
     if s.projDiv>1.0:
       inc spikes
       if spikes<=3:
         echo &"spike T={$T} threshold={float64(threshold):.4g} cold={cold} step={s.steps} t={s.t:.4f} projectedDiv={s.projDiv:.4e} iters={s.lastIters} residual={float64(s.lastResidual):.4e} sealed={s.sealed} speed={s.maxSpeed:.4f}"
  echo &"diag T={$T} threshold={float64(threshold):.4g} cold={cold} steps={s.steps} spikes={spikes} worstDiv={worst:.4e} sealedSteps={sealedSteps} volErr={abs(s.volume-v0)/v0:.3e}"

proc exchange[T]() =
  let n=16
  let h=1.0/float64(n)
  let s=newSim[T](n,1,n,h)
  s.g=T(0)
  s.bodyOn=true
  s.bw=T(0.25); s.bh=T(0.25)
  s.bx=T(0.5); s.bz=T(0.53)
  s.ratio=T(0.5)
  s.rasterBody(true)
  var eta=newSeq[float64](n)
  for i in 0 ..< n: eta[i]=0.53
  s.fillHeight(eta)
  s.bv[2]=T(-0.7); s.bv[0]=T(0.3)
  let dt=T(0.005)
  let v0=s.bv
  s.classify()
  proc liquidMomentum(): array[2,float64] =
    for c in 0 ..< s.C.len:
      if s.mask[c]==cellFluid:
        result[0] += 0.5*float64(s.u[0][s.lf(c,0)]+s.u[0][s.uf2(c,0)])*h*h*h
        result[1] += 0.5*float64(s.u[2][s.lf(c,2)]+s.u[2][s.uf2(c,2)])*h*h*h
  let before=liquidMomentum()
  s.project(dt,gravity=false)
  let after=liquidMomentum()
  let jp=s.bc.gatherWrench(s.p)
  let mass=float64(s.ratio*s.bw*s.bh*s.h)
  # Pressure impulse exerted by the liquid-side pressure on the body is +p*A*d.
  # The reaction on the liquid control volume across that face is the negative.
  var lx,lz=0.0
  for cf in s.bc.faces:
    let impulse= -float64(dt)*float64(s.p[int(cf.cell)])*float64(s.bc.area)*float64(cf.sign)
    if cf.axis==0: lx+=impulse
    if cf.axis==2: lz+=impulse
  let bx=mass*float64(s.bv[0]-v0[0])
  let bz=mass*float64(s.bv[2]-v0[2])
  let px=float64(dt*jp[0])
  let pz=float64(dt*jp[2])
  let scale=sqrt(px*px+pz*pz)

  echo &"exchange T={$T} body=({bx:.6e},{bz:.6e}) pressure=({px:.6e},{pz:.6e}) liquidReaction=({lx:.6e},{lz:.6e}) relBody={sqrt((bx-px)^2+(bz-pz)^2)/scale:.3e} relSum={sqrt((bx+lx)^2+(bz+lz)^2)/scale:.3e} totalLiquidChange=({after[0]-before[0]:.6e},{after[1]-before[1]:.6e}) div={s.projDiv:.3e}"

proc main() =
  if paramCount()>0 and paramStr(1)=="exchange":
    exchange[float64]()
    exchange[float32]()
  else:
    diagDam[float64](1e-4,false)
    diagDam[float32](float32(1e-4),false)
    diagDam[float32](float32(1e-4),true)
    diagDam[float32](float32(0.05),false)
    diagDam[float64](0.05,false)
main()
