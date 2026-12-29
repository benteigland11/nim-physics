## Build Slice 70 — world, walls, determinism, allocations and compatibility.
import std/[math, strutils, strformat, unittest, times]
import nim_physics
import ./slice70_free_surface_gates
import ./slice68_compat_scenes
import ./slice70_compat_scenes

type Mixed70[T] = object
  s: Scene70[T]
  dynamic: seq[BodyHandle]
  paddle, sleeper, launcher: BodyHandle

proc mixed70[T](): Mixed70[T] =
  let h=1.0/16
  result.s=make70[T](16,16,16,h,sleep=true)
  # Uneven initial liquid provides a wave that reaches the sleeping body downstream.
  var heights=newSeq[float64](256)
  for j in 0..<16:
    for i in 0..<16:
      heights[j*16+i]=(if i<6: 0.62 else: 0.428)
  let floating=result.s.box70(v[T](0.35,0.25,0.52),v[T](0.30,0.20,0.12),0.5)
  let sinking=result.s.sphere70(v[T](0.35,0.55,0.45),0.10,2)
  let c=buildCompoundShape[T]([
    compoundChildInput(boxShape(vec3(T(0.08),T(0.08),T(0.06))),transform(identityQuat[T](),vec3(T(-0.08),T(0),T(0))),mass=T(0.0768)),
    compoundChildInput(sphereShape(T(0.07)),transform(identityQuat[T](),vec3(T(0.10),T(0),T(0))),mass=T(0.0718))])
  let compound=result.s.w.createCompoundBody(c,btDynamic,vec3(T(0.45),T(0.80),T(0.52)))
  result.s.w.setEulerianTwoWay(result.s.fh,compound)
  result.paddle=result.s.box70(v[T](0.08,0.5,0.45),v[T](0.0625,0.25,0.25),1,btKinematic)
  result.sleeper=result.s.sphere70(v[T](0.78,0.35,0.40),0.09,0.5)
  result.launcher=result.s.sphere70(v[T](0.80,0.78,0.85),0.04,1)
  result.s.w.arena.getState(result.launcher).linVel=v[T](5,0,0)
  # Fill around bodies by setting fractions, leaving occupied body cells out of the initial liquid.
  result.s.fl.setEulerianLiquidFractions(result.s.fl.columnFill70(heights))
  result.dynamic = @[floating,sinking,compound,result.sleeper,result.launcher]
  let idx=int(result.s.w.arena.denseIndex(result.sleeper))
  result.s.w.arena.setSleeping(idx)

proc paddle70[T](x: var Mixed70[T]; step: int) =
  let phase=2*PI*float64(step)/60.0
  let velocity=0.3*cos(phase)
  x.s.w.arena.getState(x.paddle).linVel=v[T](velocity,0,0)
  var p=x.s.w.arena.getSim(x.paddle).pos
  p.x=p.x+T(velocity*dt70)
  x.s.w.arena.getSim(x.paddle).pos=p

proc bodyExtent70[T](s: var Scene70[T]; b: BodyHandle): tuple[lo,hi: array[3,float64]] =
  let sim=s.w.arena.getSim(b)
  if sim.colliderKind==ckCompound:
    result.lo=[Inf,Inf,Inf]; result.hi=[-Inf,-Inf,-Inf]
    for ch in s.w.compounds[int(sim.staticColliderIdx)].children:
      let p=sim.pos+rotate(sim.rot,ch.localXf.translation)
      let r=normalize(sim.rot*ch.localXf.rotation)
      for a in 0..2:
        for sg in [-1,1]:
          var e=[T(0),T(0),T(0)]
          e[a]=T(sg)
          let axis=vec3(e[0],e[1],e[2])
          let point=p+rotate(r,supportLocal(ch.shape,rotate(conj(r),axis)))
          let val=float64(dot(point,axis))*float64(sg)
          if sg<0: result.lo[a]=val else: result.hi[a]=val
  else:
    let sh=sim.shape
    if sh.kind==skSphere:
      let p=sim.pos
      let r=float64(sh.radius)
      let c=[float64(p.x),float64(p.y),float64(p.z)]
      for a in 0..2:
        result.lo[a]=c[a]-r
        result.hi[a]=c[a]+r
    else:
      result=s.boxBounds70(b,sh.halfExtents*T(2))

proc worldRun70[T](parallel: bool; steps: int; m: var Metrics70): uint64 =
  var x=mixed70[T]()
  var pool: ForkJoinPool
  if parallel: pool=initForkJoinPool(4)
  defer:
    if parallel: pool.shutdown()
  let si=int(x.s.w.arena.denseIndex(x.sleeper))
  var woke=false
  var maxPen=0.0
  var walls=0
  doAssert x.s.w.arena.isSleeping(si)
  for step in 0..<steps:
    x.paddle70(step)
    if parallel:
      x.s.w.stepParallel(T(dt70),pool)
      x.s.fl.mass70(m)
      inc m.steps
      m.retries+=x.s.fl.freeSurface.stats.pressureRetries
      m.divergence=max(m.divergence,float64(x.s.fl.freeSurface.stats.projectedDivergence))
      doAssert float64(x.s.fl.freeSurface.stats.projectedDivergence)<=pick[T](1e-5,1e-2)
    else:
      x.s.step70(m)
    if not x.s.w.arena.isSleeping(si): woke=true
    walls+=x.s.fl.freeSurface.stats.wallContacts
    for b in x.dynamic:
      let bb=x.s.bodyExtent70(b)
      for a in 0..2:
        maxPen=max(maxPen,max(-bb.lo[a],bb.hi[a]-1.0))
      let p=x.s.pos70(b)
      doAssert finite70(p.x) and finite70(p.y) and finite70(p.z)
  echo &"S70-8 T={$T} parallel={parallel} steps={steps} woke={woke} wallContacts={walls} maxPenetration={maxPen:.3e} hash={toHex(worldStateHash(x.s.w))}"
  doAssert maxPen<=1e-4/16.0
  if steps>=120:
    doAssert woke,"sleeping body did not wake"
    doAssert walls>0
  worldStateHash(x.s.w)

proc determinism70[T]() =
  let t0=cpuTime()
  var m: Metrics70
  let a=worldRun70[T](false,120,m)
  let b=worldRun70[T](false,120,m)
  let c=worldRun70[T](true,120,m)
  doAssert a==b and a==c
  let short=worldRun70[T](false,30,m)
  echo "S70-8 cross-GC T=",$T," steps=30 hash=",toHex(short)," mm=",
    (when defined(gcArc): "arc" elif defined(gcOrc): "orc" else: "other")
  report70[T]("S70-8",m,t0)

proc allocations70[T]() =
  var x=mixed70[T]()
  for step in 0..<20:
    x.paddle70(step)
    x.s.w.step(T(dt70))
  var count=0
  for step in 20..<40:
    x.paddle70(step)
    when defined(nimAllocStats):
      let before=getAllocStats()
      x.s.w.step(T(dt70))
      let deltaAlloc=getAllocStats()-before
      let rendered = $(deltaAlloc)
      let a=rendered.find("allocCount: ")
      let e=rendered.find(",",a)
      count+=parseInt(rendered[a+12..<e])
    else:
      x.s.w.step(T(dt70))
  echo "S70-8 allocations T=",$T," count=",count
  when defined(nimAllocStats):
    doAssert count==0,"free-surface world steps allocated"
  else:
    doAssert false,"allocation test requires -d:nimAllocStats"
  var m: Metrics70
  x.s.fl.mass70(m)

const golden70 = [
  ["BE90113D55DFF8C4","6D27251A5993CACD","645B772F4526A3A4","3B2CC5C1C58DE6E2","1BCE3C2D658BDCF3","90D20C6F7BD4E980","82BB998BA1AA2012"],
  ["0815717E71694357","8DB7AE414CA7F389","F2D7154041C3B0E8","710626F2866BEEA2","0C0EE3EEA073F30C","42528DC08A3109EA","BECC0F962AA7767A"]
]

proc compatibility70[T]() =
  let p=(when T is float32: 1 else: 0)
  for i,name in compatNames:
    let got=compatRun[T](name,false)
    doAssert toHex(got)==golden70[p][i],name & " hash " & toHex(got)
  for i,name in twoWayCompatNames:
    var w=twoWayCompatScene[T](name)
    for _ in 0..<10: w.step(T(dt70))
    let got=worldStateHash(w)
    doAssert toHex(got)==golden70[p][5+i],name & " hash " & toHex(got)

  for twoWay in [false,true]:
    var hashes: array[2,uint64]
    for toggle in 0..1:
      var w=twoWayCompatScene[T]("twoWayClosed")
      let fh=EulerianHandle(0'i32)
      if not twoWay:
        w.setEulerianTwoWay(fh,w.eulerianTwoWayBodies(fh)[0],false)
        w.setEulerianTwoWay(fh,w.eulerianTwoWayBodies(fh)[0],false)
      if toggle==1:
        w.setEulerianFreeSurface(fh,defaultFreeSurfaceConfig[T]())
        w.disableEulerianFreeSurface(fh)
        doAssert not w.eulerian(fh).eulerianFreeSurfaceEnabled()
      for _ in 0..<10: w.step(T(dt70))
      hashes[toggle]=worldStateHash(w)
    doAssert hashes[0]==hashes[1],"enable/disable changed the legacy run"

  var s=make70[T](8,8,8,0.125)
  s.pool70(0.5)
  s.w.step(T(dt70))
  let refused=saveWorldBytes(s.w)
  doAssert refused.error==seUnsupportedActiveSubsystem
  echo "S70-10 T=",$T," legacy hashes match; toggle equivalent; snapshot refused"

suite "Slice 70 world":
  test "S70-8 serial, parallel and repeated world runs":
    determinism70[float64]()
    determinism70[float32]()
  test "S70-8 zero allocations after warm-up":
    allocations70[float64]()
    allocations70[float32]()
  test "S70-10 legacy compatibility and snapshot refusal":
    compatibility70[float64]()
    compatibility70[float32]()
