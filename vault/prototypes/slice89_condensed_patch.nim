
# ---- Slice 89 prototype (cycle 353): condensed flex-host coupling (fix A) ----
var fxCondensed* = false
var fxPredF*, fxPredT*: seq[array[3, float64]]

proc fxDry[T: SomeFloat](w: var PhysicsWorld[T]; i, d: int; h: T; dv, dw: Vec3[T]): tuple[jf, jt: Vec3[T]] =
  let saved = w.flex.slots[i].body
  let v0 = w.arena.states[d].linVel
  let a0 = w.arena.states[d].angVel
  w.arena.states[d].linVel = v0 + dv + w.cfg.gravity*h
  w.arena.states[d].angVel = a0 + dw
  fxAdvanceOne(addr w, i, h)
  result = (w.flex.slots[i].body.state.pendingForce, w.flex.slots[i].body.state.pendingTorque)
  w.flex.slots[i].body = saved
  w.arena.states[d].linVel = v0
  w.arena.states[d].angVel = a0

proc fxPredict[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  if fxPredF.len < w.flex.slots.len:
    fxPredF.setLen(w.flex.slots.len); fxPredT.setLen(w.flex.slots.len)
  for i in 0 ..< w.flex.slots.len:
    fxPredF[i] = [0.0,0.0,0.0]; fxPredT[i] = [0.0,0.0,0.0]
  var done: seq[int]
  for i0 in 0 ..< w.flex.slots.len:
    if not w.flex.slots[i0].alive: continue
    let host = w.flex.slots[i0].body.def.host
    let d = int(w.arena.denseIndex(host))
    if d < 0 or w.arena.sims[d].kind != btDynamic or d in done: continue
    done.add d
    var members: seq[int]
    for i in 0 ..< w.flex.slots.len:
      if w.flex.slots[i].alive and w.flex.slots[i].body.def.host == host: members.add i
    const eps = 1e-3
    var J0: seq[array[6, float64]]
    var Ks: seq[array[6, array[6, float64]]]
    var Jt: array[6, float64]
    var K: array[6, array[6, float64]]
    for i in members:
      let b0 = w.fxDry(i, d, h, zeroVec3[T](), zeroVec3[T]())
      var j0 = [float64(b0.jf.x), float64(b0.jf.y), float64(b0.jf.z), float64(b0.jt.x), float64(b0.jt.y), float64(b0.jt.z)]
      var ki: array[6, array[6, float64]]
      for c in 0 ..< 6:
        var dv, dw = zeroVec3[T]()
        case c
        of 0: dv.x = T(eps)
        of 1: dv.y = T(eps)
        of 2: dv.z = T(eps)
        of 3: dw.x = T(eps)
        of 4: dw.y = T(eps)
        else: dw.z = T(eps)
        let bb = w.fxDry(i, d, h, dv, dw)
        let jj = [float64(bb.jf.x), float64(bb.jf.y), float64(bb.jf.z), float64(bb.jt.x), float64(bb.jt.y), float64(bb.jt.z)]
        for r in 0 ..< 6: ki[r][c] = (jj[r]-j0[r])/eps
      J0.add j0; Ks.add ki
      for r in 0 ..< 6:
        Jt[r] += j0[r]
        for c in 0 ..< 6: K[r][c] += ki[r][c]
    # (I - Minv K) dv = Minv J0
    let im = float64(w.arena.states[d].invMass)
    let II = w.arena.sims[d].invInertiaWorld
    var Mi: array[6, array[6, float64]]
    for k in 0 ..< 3: Mi[k][k] = im
    for r in 0 ..< 3:
      for c in 0 ..< 3:
        let col = II.cols[c]
        Mi[3+r][3+c] = float64(if r == 0: col.x elif r == 1: col.y else: col.z)
    var A: array[6, array[7, float64]]
    for r in 0 ..< 6:
      for c in 0 ..< 6:
        var s = 0.0
        for k in 0 ..< 6: s += Mi[r][k]*K[k][c]
        A[r][c] = (if r == c: 1.0 else: 0.0) - s
      var s = 0.0
      for k in 0 ..< 6: s += Mi[r][k]*Jt[k]
      A[r][6] = s
    for p in 0 ..< 6:
      var best = p
      for r in p+1 ..< 6:
        if abs(A[r][p]) > abs(A[best][p]): best = r
      swap(A[p], A[best])
      for r in 0 ..< 6:
        if r != p:
          let f = A[r][p]/A[p][p]
          for c in p .. 6: A[r][c] -= f*A[p][c]
    var x: array[6, float64]
    for r in 0 ..< 6: x[r] = A[r][6]/A[r][r]
    w.fxWakeHost(host)
    w.arena.states[d].linVel = w.arena.states[d].linVel + vec3(T(x[0]), T(x[1]), T(x[2]))
    w.arena.states[d].angVel = w.arena.states[d].angVel + vec3(T(x[3]), T(x[4]), T(x[5]))
    for m, i in members:
      for r in 0 ..< 3:
        var sf = J0[m][r]
        var st = J0[m][3+r]
        for c in 0 ..< 6:
          sf += Ks[m][r][c]*x[c]
          st += Ks[m][3+r][c]*x[c]
        fxPredF[i][r] = sf; fxPredT[i][r] = st
