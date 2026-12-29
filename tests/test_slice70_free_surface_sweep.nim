## Build Slice 70 — deterministic adversarial sweep and failure handling.
import std/[math, strutils, strformat, unittest, times]
import nim_physics
import ./slice70_free_surface_gates

proc fluidHash70[T](f: EulerianFluid[T]): uint64 =
  var h=initStateHasher()
  h.hashEulerianFluid(f)
  h.finish()

proc field70(d: NumericalDiagnostic): string =
  if d.field == nil: "" else: $d.field

proc allowed70(d: NumericalDiagnostic): bool =
  field70(d) in ["freeSurface.cfl","freeSurface.sealed","freeSurface.pressure","freeSurface.volume","freeSurface.wall"]

type SweepCase70 = object
  n, placement: int
  ratio, fill, dt, speed: float64
  sloped: bool
  small: bool

proc runSweepCase70[T](c: SweepCase70; m: var Metrics70): string =
  let n=c.n
  let h=1.0/float64(n)
  var s=make70[T](n,n,n,h)
  var heights=newSeq[float64](n*n)
  for j in 0..<n:
    for i in 0..<n:
      var z=c.fill
      if c.sloped:
        z += 0.5*min(c.fill,1.0-c.fill)*(2.0*(float64(i)+0.5)/float64(n)-1.0)
      heights[j*n+i]=z
  s.fl.setEulerianLiquidFractions(s.fl.columnFill70(heights))
  let r=(if c.small: 0.25*h else: 1.5*h)
  var x=0.5
  var z=c.fill
  if c.placement==1: x=1.0-r
  elif c.placement==2: z=max(r,0.5*c.fill)
  z=clamp(z,r,1.0-r)
  let b=s.sphere70(v[T](x,0.5,z),r,c.ratio)
  s.w.arena.getState(b).linVel=v[T](c.speed,0,0)
  for step in 0..<20:
    let before=fluidHash70(s.fl)
    try:
      s.w.step(T(c.dt))
    except NumericalError as e:
      doAssert allowed70(e.diagnostic),"unexpected numerical failure: "&e.msg
      doAssert e.diagnostic.rollback==nrRestored,"failure did not report rollback: "&e.msg
      doAssert fluidHash70(s.fl)==before,"failed step did not restore the fluid"
      return field70(e.diagnostic)
    s.fl.mass70(m)
    inc m.steps
    let st=s.fl.eulerianFreeSurfaceStats()
    m.retries+=st.pressureRetries
    m.divergence=max(m.divergence,float64(st.projectedDivergence))
    doAssert finite70(st.projectedDivergence)
    doAssert finite70(s.fl.freeSurface.divergenceRatio) and s.fl.freeSurface.divergenceRatio <= 1.0,
      "sweep projected divergence " & $st.projectedDivergence
    let p=s.pos70(b)
    let vv=s.vel70(b)
    for a in [p.x,p.y,p.z,vv.x,vv.y,vv.z]:
      doAssert finite70(a),"non-finite body"
    let tol=1e-4*h+pick[T](1e-12,1e-6)
    for a in [float64(p.x),float64(p.y),float64(p.z)]:
      doAssert a-r>= -tol and a+r<=1.0+tol,"sweep body left the domain"
  ""

proc sweep70[T]() =
  let t0=cpuTime()
  var m: Metrics70
  var completed=0
  for k in 0..<48:
    let c=SweepCase70(
      n:[8,12,16][k mod 3],
      ratio:[0.05,0.5,2.0,20.0][(k div 3) mod 4],
      fill:[0.0,0.0001,0.5,0.98,1.0][(k + k div 12) mod 5],
      dt:[1.0/240,1.0/60,1.0/15][(k + 2*(k div 4)) mod 3],
      speed:[0.0,1.0,5.0][(k div 2 + k) mod 3],
      sloped:(k mod 2==1),
      placement:(k div 5) mod 3,
      small:(k mod 8==0))
    let outcome=runSweepCase70[T](c,m)
    if outcome.len==0: inc completed
    else: echo "S70-9 T=",$T," case ",k," failure ",outcome," ",c
  var nominal=0
  for ratio in [0.05,0.5,2.0,20.0]:
    for speed in [0.0,0.5,1.0]:
      let c=SweepCase70(n:12,ratio:ratio,fill:0.5,dt:dt70,speed:speed)
      let outcome=runSweepCase70[T](c,m)
      if outcome.len==0: inc nominal
      else: echo "S70-9 T=",$T," nominal failure ",outcome," ",c
  echo "S70-9 T=",$T," sweep completed=",completed,"/48 nominal completed=",nominal,"/12"
  doAssert completed>=36
  doAssert nominal==12
  report70[T]("S70-9 sweep",m,t0)

proc failWorld70[T](s: var Scene70[T]; dt=dt70): NumericalDiagnostic =
  try:
    s.w.step(T(dt))
  except NumericalError as e:
    return e.diagnostic
  default(NumericalDiagnostic)

proc dedicated70[T]() =
  let t0=cpuTime()
  var m: Metrics70
  let g=v[T](0,0,-g70)

  # 1. Mixed sealed and free-surface compartments.
  block:
    var s=make70[T](9,4,8,0.125)
    s.fl.setSolidBox(v[T](0.5,0,0),v[T](0.625,0.5,1))
    s.w.step(T(dt70))
    s.pool70(1.0,0,0.5)
    s.pool70(0.5,0.625,1.125)
    let before=fluidHash70(s.fl)
    var failed=""
    try: s.fl.stepEulerian(T(dt70),g)
    except NumericalError as e: failed=field70(e.diagnostic)
    doAssert failed=="freeSurface.sealed","standalone sealed: "&failed
    doAssert fluidHash70(s.fl)==before
    var saved=s.w
    let hs=worldStateHash(saved)
    let d=s.failWorld70()
    doAssert field70(d)=="freeSurface.sealed","world sealed: "&describe(d)
    s.w=saved
    doAssert worldStateHash(s.w)==hs
    s.fl.clearEulerianLiquid()
    s.pool70(0.5)
    s.step70(m)
    echo "S70-9 T=",$T," mixed sealed compartment rejected and restored"

  # 2. Completely filled and nearly filled domains.
  for fill in [1.0,0.98]:
    var s=make70[T](8,8,8,0.125)
    var c=newSeq[T](512)
    for i in 0..<512: c[i]=T(fill)
    if fill<1:
      for i in 0..<512:
        c[i]=(if i div 64 == 7: T(0.84) else: T(1))
    s.fl.setEulerianLiquidFractions(c)
    for _ in 0..<10: s.step70(m)
    echo "S70-9 T=",$T," fill=",fill," completed; sealed=",s.fl.freeSurface.stats.sealedComponents

  # 3. Kinematic body moving in a completely filled domain.
  block:
    let h=0.125
    var s=make70[T](8,8,8,h)
    # The piston starts at the left boundary and advances into the completely filled tank.
    let b=s.cube70(v[T](-0.125,0.5,0.5),0.25,1,btKinematic)
    s.pool70(1)
    s.step70(m)
    var saved=s.w
    let hs=worldStateHash(saved)
    s.w.arena.getState(b).linVel=v[T](3.75,0,0)
    var d=default(NumericalDiagnostic)
    for _ in 0..<10:
      let next=s.pos70(b)+s.vel70(b)*T(dt70)
      s.w.arena.getSim(b).pos=next
      d=s.failWorld70()
      if not d.isOk: break
      # The body swept some liquid; any accepted step must still conserve it.
      s.fl.mass70(m)
    doAssert not d.isOk and allowed70(d),"moving body in a filled domain did not fail"
    echo "S70-9 T=",$T," sealed moving body failure=",field70(d)
    s.w=saved
    doAssert worldStateHash(s.w)==hs
    s.step70(m)

  # 4. CFL and pressure failures, rollback under each numerical policy.
  for kind in 0..1:
    var s=make70[T](16,2,12,1.0/16,periodic=[false,true,false])
    s.pool70(0.5,0,0.5)
    s.step70(m)
    var saved=s.w
    let hs=worldStateHash(saved)
    let before=fluidHash70(s.fl)
    let expected=(if kind==0: "freeSurface.cfl" else: "freeSurface.pressure")
    let dt=(if kind==0: 0.1 else: 0.05)
    if kind==0: s.fl.cfg.maxSubsteps=1
    else:
      s.fl.cfg.cgMaxIter=1
      # Remove the warm start so that one iteration cannot settle the system.
      s.fl.freeSurface.hasProjection=false
    let startHash=(if kind==0: before else: fluidHash70(s.fl))
    var failed=""
    try: s.fl.stepEulerian(T(dt),g)
    except NumericalError as e:
      failed=field70(e.diagnostic)
      doAssert e.diagnostic.rollback==nrRestored
    doAssert failed==expected,"expected "&expected&" got "&failed
    doAssert fluidHash70(s.fl)==startHash
    for policy in [npStrict,npSkipReported,npLegacyOff]:
      var w=s.w
      w.setNumericalPolicy(policy)
      var d: NumericalDiagnostic
      try:
        d=w.tryStep(T(dt))
      except NumericalError as e:
        doAssert policy==npStrict,"non-strict step raised: "&e.msg
        d=e.diagnostic
      doAssert field70(d)==expected,"policy "& $policy&" returned "&describe(d)
      doAssert fluidHash70(w.eulerian(s.fh))==startHash
    s.w=saved
    doAssert worldStateHash(s.w)==hs
    s.step70(m)
    echo "S70-9 T=",$T," ",expected," rolled back under strict, skip and legacy policies"

  # 5. Atomic rejection of invalid API calls.
  block:
    var s=make70[T](8,8,8,0.125)
    s.pool70(0.5)
    s.step70(m)
    var rejected=0
    template reject(name: string; body: untyped) =
      block:
        let before=worldStateHash(s.w)
        var bad=false
        try:
          body
        except NumericalError as e:
          doAssert false,name & " raised NumericalError: " & e.msg
        except ValueError:
          bad=true
        doAssert bad,"accepted invalid call: "&name
        doAssert worldStateHash(s.w)==before,"invalid call changed world: "&name
        inc rejected
    reject("inverted fill"): s.fl.fillEulerianLiquidBox(v[T](0.5,0,0),v[T](0.1,1,1))
    reject("nonfinite fill"): s.w.fillEulerianLiquid(s.fh,v[T](NaN,0,0),v[T](1,1,1))
    reject("zero radius"): s.fl.fillEulerianLiquidSphere(v[T](0.5,0.5,0.5),T(0))
    reject("fraction length"): s.fl.setEulerianLiquidFractions(@[T(0)])
    reject("fraction range"):
      var c=newSeq[T](512); c[0]=T(1.1)
      s.fl.setEulerianLiquidFractions(c)
    reject("fraction NaN"):
      var c=newSeq[T](512); c[0]=T(NaN)
      s.fl.setEulerianLiquidFractions(c)
    reject("config"):
      var c=defaultFreeSurfaceConfig[T](); c.cfl=T(0.9)
      s.w.setEulerianFreeSurface(s.fh,c)
    reject("zero config"): s.fl.enableEulerianFreeSurface(default(FreeSurfaceConfig[T]))
    reject("smoke"): s.fl.addSmokeSphere(v[T](0.5,0.5,0.8),T(0.1),T(1),T(1))

    for kind in 0..<7:
      var w=make70[T](8,8,8,0.125)
      w.w.disableEulerianFreeSurface(w.fh)
      case kind
      of 0: w.fl.cfg.boundary[0]=ebOpen
      of 1: 
        w.fl.cfg.boundary[4]=ebPeriodic
        w.fl.cfg.boundary[5]=ebPeriodic
        w.fl.dims.periodic[2]=true
      of 2: w.w.cfg.gravity=v[T](1,0,-1)
      of 3: w.fl.cfg.nu=T(0.01)
      of 4:
        w.fl.addSmokeSphere(v[T](0.5,0.5,0.5),T(0.2),T(1),T(1))
        doAssert w.fl.density[0] == T(0) and w.fl.density[w.fl.ci70(4,4,4)] > T(0)
      of 5: w.fl.cfg.vorticityEps=T(0.1)
      else: w.fl.cfg.buoyBeta=T(1)
      let before=worldStateHash(w.w)
      var bad=false
      try: w.w.setEulerianFreeSurface(w.fh,defaultFreeSurfaceConfig[T]())
      except NumericalError as e: doAssert false,e.msg
      except ValueError: bad=true
      doAssert bad,"enabled unsupported configuration "& $kind
      doAssert worldStateHash(w.w)==before

      # Changing the same setting after enabling must fail preflight without advancing.
      w.fl.dims.periodic[2]=false
      w.fl.cfg.boundary=defaultEulerianConfig[T](8,8,8,T(0.125)).boundary
      w.fl.cfg.nu=T(0); w.fl.cfg.vorticityEps=T(0); w.fl.cfg.buoyBeta=T(0)
      w.w.cfg.gravity=g
      for i in 0..<w.fl.density.len:
        w.fl.density[i]=T(0); w.fl.temperature[i]=T(0)
      w.w.setEulerianFreeSurface(w.fh,defaultFreeSurfaceConfig[T]())
      case kind
      of 0: w.fl.cfg.boundary[0]=ebOpen
      of 1:
        w.fl.cfg.boundary[4]=ebPeriodic
        w.fl.cfg.boundary[5]=ebPeriodic
        w.fl.dims.periodic[2]=true
      of 2: w.w.cfg.gravity=v[T](1,0,-1)
      of 3: w.fl.cfg.nu=T(0.01)
      of 4: w.fl.density[0]=T(1)
      of 5: w.fl.cfg.vorticityEps=T(0.1)
      else: w.fl.cfg.buoyBeta=T(1)
      let d=w.failWorld70()
      doAssert d.fault==nfOutOfRange and d.phase==npPreStep,"preflight "& $kind&": "&describe(d)
      doAssert w.fl.time==T(0)
      inc rejected
    echo "S70-9 T=",$T," rejected invalid calls=",rejected

  # 6. Registration order and removal.
  block:
    var hashes: array[2,uint64]
    for order in 0..1:
      var s=make70[T](8,8,8,0.125)
      if order==0: s.w.disableEulerianFreeSurface(s.fh)
      let b=s.cube70(v[T](0.5,0.5,0.5),0.25,0.5)
      if order==0: s.w.setEulerianFreeSurface(s.fh,defaultFreeSurfaceConfig[T]())
      s.pool70(0.5)
      for _ in 0..<20: s.step70(m)
      hashes[order]=worldStateHash(s.w)
    doAssert hashes[0]==hashes[1],"registration order changed the result"
    for remove in 0..1:
      var s=make70[T](8,8,8,0.125)
      let b=s.cube70(v[T](0.5,0.5,0.4),0.25,0.5)
      s.pool70(0.5)
      s.step70(m)
      if remove==0: s.w.setEulerianTwoWay(s.fh,b,false)
      else: doAssert s.w.destroyBody(b)
      s.step70(m)
      if remove==1:
        for x in s.fl.freeSurface.solid: doAssert x==0
    echo "S70-9 T=",$T," registration order and removal passed"

  # 7. Six walls and a periodic side.
  block:
    for axis in 0..2:
      for dir in [-1,1]:
        var s=make70[T](8,8,8,0.125,gravity=[0.0,0.0,0.0])
        let b=s.sphere70(v[T](0.5,0.5,0.5),0.1,1)
        var vel=[0.0,0.0,0.0]
        vel[axis]=5.0*float64(dir)
        s.w.arena.getState(b).linVel=v[T](vel[0],vel[1],vel[2])
        for _ in 0..<12: s.step70(m)
        let p=s.pos70(b)
        let x=[float64(p.x),float64(p.y),float64(p.z)][axis]
        let vv=s.vel70(b)
        let speed=[float64(vv.x),float64(vv.y),float64(vv.z)][axis]
        let target=(if dir<0: 0.1 else: 0.9)
        doAssert abs(x-target)<=1e-4*0.125,"wall containment "& $axis&" "& $dir&": "& $x
        doAssert abs(speed)<=1e-12
    var s=make70[T](8,8,8,0.125,periodic=[true,false,false],gravity=[0.0,0.0,0.0])
    let b=s.sphere70(v[T](0.9,0.5,0.5),0.1,1)
    s.w.arena.getState(b).linVel=v[T](5,0,0)
    s.step70(m)
    doAssert s.pos70(b).x>T(0.97) and s.vel70(b).x==T(5)
    doAssert s.fl.freeSurface.stats.wallContacts==0
    echo "S70-9 T=",$T," six-wall containment and periodic passage passed"
  report70[T]("S70-9 dedicated",m,t0)

suite "Slice 70 adversarial sweep":
  test "S70-9 sweep float64": sweep70[float64]()
  test "S70-9 sweep float32": sweep70[float32]()
  test "S70-9 dedicated failures float64": dedicated70[float64]()
  test "S70-9 dedicated failures float32": dedicated70[float32]()
