import std/[math, strformat]
import ./slice88_common
import ./slice88_energy

type Pair*[T] = object
  w*: PhysicsWorld[T]
  host*: BodyHandle
  beams*: array[2, FlexHandle]

proc makePair*[T: SomeFloat](ratio: float64; spinAxis: Vec3[T]; specificInertia = 150.0): Pair[T] =
  result.w = world88[T]()
  result.host = result.w.body88(btDynamic, 100.0)
  var d1 = kaneDef88[T](result.host, 8, 4)
  var d2 = d1
  d2.axisLocal = v88[T](-1,0,0)
  let mass = 2.0*float64(flexBeamMassProperties(d1).mass)
  let hostMass = mass/ratio
  # The host's radius of gyration is sqrt(150) m unless another value is given.
  result.w.setInertia88(result.host, hostMass, hostMass*specificInertia, [d1,d2])
  result.beams[0] = result.w.addFlexBeam(d1)
  result.beams[1] = result.w.addFlexBeam(d2)
  for i, b in result.beams:
    let sign = if i == 0: T(1) else: T(-1)
    result.w.setFlexModalState(b, [sign*T(0.2),T(0),T(0),T(0)], [T(0),T(0),T(0),T(0)])
  discard result.w.setBodyAngVel(result.host, spinAxis)

proc totalMomentum*[T: SomeFloat](p: Pair[T]): tuple[lin, ang: Vec3[float64]] =
  let d = int(p.w.arena.denseIndex(p.host))
  let st = p.w.arena.states[d]
  let sm = p.w.arena.sims[d]
  let m = 1.0/float64(st.invMass)
  var lin = vec3(float64(st.linVel.x)*m,float64(st.linVel.y)*m,float64(st.linVel.z)*m)
  let wb = rotate(conj(sm.rot),st.angVel)
  let hb = vec3(float64(wb.x)/float64(sm.invInertiaBody.x),
                float64(wb.y)/float64(sm.invInertiaBody.y),
                float64(wb.z)/float64(sm.invInertiaBody.z))
  let hwin = rotate(sm.rot, vec3(T(hb.x),T(hb.y),T(hb.z)))
  var ang = vec3(float64(hwin.x),float64(hwin.y),float64(hwin.z))
  for b in p.beams:
    let r = p.w.flexRelativeMomentum(b)
    lin = lin + vec3(float64(r.linear.x),float64(r.linear.y),float64(r.linear.z))
    ang = ang + vec3(float64(r.angular.x),float64(r.angular.y),float64(r.angular.z))
    if p.w.flexBodyView(b).state.pending:
      let s = p.w.flexBodyView(b).state
      lin = lin + vec3(float64(s.pendingForce.x),float64(s.pendingForce.y),float64(s.pendingForce.z))
      ang = ang + vec3(float64(s.pendingTorque.x),float64(s.pendingTorque.y),float64(s.pendingTorque.z))
  for b in p.beams:
    let o = p.w.flexOffsetAngular88(b)
    ang = ang + vec3(o[0],o[1],o[2])
  let x = vec3(float64(sm.pos.x),float64(sm.pos.y),float64(sm.pos.z))
  ang = ang + cross(x,lin)
  (lin,ang)

proc totalEnergy*[T: SomeFloat](p: Pair[T]): float64 =
  let d = int(p.w.arena.denseIndex(p.host))
  let st = p.w.arena.states[d]
  let sm = p.w.arena.sims[d]
  result = 0.5*float64(lengthSq(st.linVel))/float64(st.invMass)
  let wb = rotate(conj(sm.rot),st.angVel)
  result += 0.5*(float64(wb.x*wb.x)/float64(sm.invInertiaBody.x)+
                 float64(wb.y*wb.y)/float64(sm.invInertiaBody.y)+
                 float64(wb.z*wb.z)/float64(sm.invInertiaBody.z))
  for b in p.beams:
    result += float64(p.w.flexEnergy(b).total) + p.w.flexCouplingEnergy(b)

