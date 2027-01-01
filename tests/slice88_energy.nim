## Physical kinetic energy of a flexible beam, including its coupling to the host.
import std/math
import ./slice88_common

proc f64v88*[T: SomeFloat](v: Vec3[T]): Fv[float64] =
  [float64(v.x), float64(v.y), float64(v.z)]

proc flexCouplingEnergy*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): float64 =
  ## Absolute beam kinetic energy minus the undeformed rigid energy already carried
  ## by the host and minus the relative modal kinetic energy.
  let b = unsafeAddr w.flexBodyView(h)
  let d = int(w.arena.denseIndex(b.def.host))
  let st = w.arena.states[d]
  let sm = w.arena.sims[d]
  var V, W: Fv[float64]
  if sm.kind != btStatic:
    V = f64v88(rotate(conj(sm.rot), st.linVel))
    W = f64v88(rotate(conj(sm.rot), st.angVel))
  let n = b.nm
  # Spatial contractions: ∫ (Ω r)·δ etc.
  let om = skew(W)
  var id: Fm[float64]
  for i in 0 ..< 3: id[i][i] = 1.0
  for k in 0 ..< 3:
    var u, ud = 0.0
    for a in 0 ..< n:
      u += float64(b.s[k][a])*float64(b.state.q[a])
      ud += float64(b.s[k][a])*float64(b.state.qd[a])
    result += V[k]*ud
    # V · (ω × u)
    let crossV = fcross(V, W)
    result += crossV[k]*u
  for k in 0 ..< 3:
    for l in 0 ..< 3:
      var ru, rd, uu, ud = 0.0
      for a in 0 ..< n:
        let qa = float64(b.state.q[a])
        # ru = ∫ r_k u_l ; p[l*3+k] = ∫ u_l r_k
        ru += float64(b.p[l*3+k][a])*qa
        rd += float64(b.p[l*3+k][a])*float64(b.state.qd[a])
        for c in 0 ..< n:
          let s = float64(b.S[k*3+l][a*n+c])
          uu += s*qa*float64(b.state.q[c])
          ud += s*qa*float64(b.state.qd[c])
      var omom, omid = 0.0
      for i in 0 ..< 3:
        omom += om[i][k]*om[i][l]
        omid += om[i][k]*id[i][l]
      result += omom*ru + omid*rd + 0.5*omom*uu + omid*ud

proc bodyKinetic88*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): float64 =
  let d = int(w.arena.denseIndex(h))
  let st = w.arena.states[d]
  let sm = w.arena.sims[d]
  if sm.kind != btDynamic: return 0.0
  result = 0.5*(float64(st.linVel.x)^2 + float64(st.linVel.y)^2 + float64(st.linVel.z)^2)/float64(st.invMass)
  let wb = rotate(conj(sm.rot), st.angVel)
  result += 0.5*(float64(wb.x)*float64(wb.x)/float64(sm.invInertiaBody.x) +
                 float64(wb.y)*float64(wb.y)/float64(sm.invInertiaBody.y) +
                 float64(wb.z)*float64(wb.z)/float64(sm.invInertiaBody.z))

proc flexOffsetAngular88*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): Fv[float64] =
  ## (∫ u dm) × V, needed when the deformed centre of mass differs from the host origin.
  let b = unsafeAddr w.flexBodyView(h)
  let d = int(w.arena.denseIndex(b.def.host))
  let u = rotate(w.arena.sims[d].rot, b[].flexDeflectionMoment())
  fcross(f64v88(u), f64v88(w.arena.states[d].linVel))
