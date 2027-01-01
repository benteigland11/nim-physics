## Build Slice 87: implicit modal yaw damping of tracked vehicles.
## Included by world_tracked.nim immediately after addTrackedReaction.

template trackYawGroundAdd(bodyArg, pointArg: untyped; modeArg: int; forceArg: untyped) =
  block:
    let gaBody = bodyArg
    var gaSlot = -1
    for gi in 0 ..< groundCount:
      if yc[].groundBodies[gi] == gaBody:
        gaSlot = gi
        break
    if gaSlot < 0 and groundCount < yc[].groundBodies.len:
      gaSlot = groundCount
      inc groundCount
      yc[].groundBodies[gaSlot] = gaBody
      for m in 0 .. 2:
        yc[].groundForce[m][gaSlot] = zeroVec3[T]()
        yc[].groundTorque[m][gaSlot] = zeroVec3[T]()
    if gaSlot >= 0:
      let gaDense = int(w.arena.denseIndex(gaBody))
      let gaCenter = emLivePose(w, gaDense).pos
      yc[].groundForce[modeArg][gaSlot] = yc[].groundForce[modeArg][gaSlot] - forceArg
      yc[].groundTorque[modeArg][gaSlot] = yc[].groundTorque[modeArg][gaSlot] -
        cross(pointArg - gaCenter, forceArg)

proc applyTrackedYawDamping[T: SomeFloat](w: PhysicsWorld[T]; v: var TrackedVehicle[T]; di: int;
    pos: Vec3[T]; rot: Quat[T]; linVel, angVel: Vec3[T]; h: T;
    fDamp, tDamp: var Vec3[T]; groundDamp: var float64) =
  let yc = addr v.yawControl
  let zeta = yc[].yawDamperZeta
  if zeta <= T(0):
    yc[].filters[0].lateral = T(0)
    yc[].filters[0].longitudinal = T(0)
    yc[].filters[1].lateral = T(0)
    yc[].filters[1].longitudinal = T(0)
    return

  var weights, centers, longUx: array[2, T]
  var stiff, modal, coeff, lam: array[3, T]
  var unitF, unitT: array[3, Vec3[T]]
  var active: array[3, bool]
  var bilateral: array[2, T]
  var centerWheel = [-1, -1]
  var dynamicGround = false
  let K = v.soil.kShear

  for side in 0 .. 1:
    let st = unsafeAddr v.states[side]
    if st[].normalLoad <= T(0): continue
    let sc = addr yc[].scratch[side]
    let tanPhi = tan(v.soil.phi)
    let area = st[].ring.width * st[].ring.pitch
    let belt = st[].omega * v.tracks[side].sprocketRadius
    var movingGround = false
    for i in 0 ..< st[].wheelContact.len:
      if st[].wheelContact[i]:
        let gi = w.trackedGroundIndex(st[].wheelGround[i])
        if gi >= 0:
          if w.arena.sims[gi].kind == btDynamic:
            movingGround = true
            dynamicGround = true
          elif w.arena.sims[gi].kind == btKinematic:
            movingGround = true
    for k in 0 ..< st[].ring.n:
      let x = sc[].x[k]
      let p = st[].shoePressure[k]
      let wt = if p <= T(0): T(0) else: area * max(T(0), v.soil.c + p * tanPhi) / K
      let point = st[].center + st[].axisX * x
      var rel = linVel + cross(angVel, point - pos)
      let wi = int(sc[].wheel[k])
      if movingGround and wi >= 0:
        rel = rel - w.trackedGroundVelocity(st[].wheelGround[wi], point)
      let ux = dot(rel, st[].axisX) - belt
      sc[].weight[k] = wt
      sc[].slipY[k] = dot(rel, st[].axisY)
      weights[side] += wt
      centers[side] += wt * x
      longUx[side] += wt * ux
    if weights[side] > T(0):
      centers[side] /= weights[side]
      longUx[side] /= weights[side]
      for k in 0 ..< st[].ring.n:
        let wt = sc[].weight[k]
        let q = sc[].x[k] - centers[side]
        stiff[side] += wt * q * q
        modal[side] += wt * q * sc[].slipY[k]
      if stiff[side] > T(1e-9):
        active[side] = true
        modal[side] /= stiff[side]
        var sumB, torqueX: T
        for k in 0 ..< st[].ring.n:
          let x = sc[].x[k]
          let basis = sc[].weight[k] * (x - centers[side]) / stiff[side]
          sc[].basis[k] = basis
          sumB += basis
          torqueX += x * basis
        unitF[side] = st[].axisY * sumB
        unitT[side] = cross(st[].center - pos, unitF[side]) +
                      cross(st[].axisX, st[].axisY) * torqueX

  if weights[0] > T(0) and weights[1] > T(0):
    var ys, aa: array[2, T]
    var ybar = T(0)
    for side in 0 .. 1:
      ys[side] = T(v.tracks[side].side) * abs(v.tracks[side].roadWheels[0].z)
      ybar += weights[side] * ys[side]
    ybar /= weights[0] + weights[1]
    for side in 0 .. 1:
      aa[side] = -(ys[side] - ybar)
      stiff[2] += weights[side] * aa[side] * aa[side]
      modal[2] += weights[side] * aa[side] * longUx[side]
    if stiff[2] > T(1e-9):
      active[2] = true
      modal[2] /= stiff[2]
      for side in 0 .. 1:
        let st = unsafeAddr v.states[side]
        bilateral[side] = weights[side] * aa[side] / stiff[2]
        centerWheel[side] = nearestTrackedWheel(st[], st[].center)
        let f = st[].axisX * bilateral[side]
        unitF[2] = unitF[2] + f
        unitT[2] = unitT[2] + cross(st[].center - pos, f)

  var totalK = T(0)
  for m in 0 .. 2:
    if active[m]: totalK += stiff[m]

  if totalK > T(0):
    let invI = w.emLiveInvInertiaWorld(di, rot)
    var normal = zeroVec3[T]()
    for side in 0 .. 1:
      if v.states[side].normalLoad > T(0):
        normal = normal + v.states[side].normal * v.states[side].normalLoad
    normal = normalizeSafe(normal)
    let invNormal = dot(normal, invI * normal)
    let inertia = if invNormal > T(0): T(1) / invNormal else: T(0)
    var gfilt = [yc[].filters[0].lateral, yc[].filters[1].lateral, yc[].filters[0].longitudinal]
    for m in 0 .. 2:
      if active[m]:
        coeff[m] = modalYawDamping(zeta, stiff[m], totalK, inertia)

    var mobility: array[3, array[3, T]]
    let invMass = w.arena.states[di].invMass
    for i in 0 .. 2:
      if not active[i]: continue
      for j in i .. 2:
        if not active[j]: continue
        mobility[i][j] = invMass * dot(unitF[i], unitF[j]) + dot(unitT[i], invI * unitT[j])

    if dynamicGround:
      var groundCount = 0
      for side in 0 .. 1:
        let st = unsafeAddr v.states[side]
        if st[].normalLoad <= T(0): continue
        let sc = unsafeAddr yc[].scratch[side]
        if active[side]:
          for k in 0 ..< st[].ring.n:
            let wi = int(sc[].wheel[k])
            if wi < 0: continue
            let gi = w.trackedGroundIndex(st[].wheelGround[wi])
            if gi >= 0 and w.arena.sims[gi].kind == btDynamic:
              let point = st[].center + st[].axisX * sc[].x[k]
              let force = st[].axisY * sc[].basis[k]
              trackYawGroundAdd(st[].wheelGround[wi], point, side, force)
        if active[2]:
          let wi = centerWheel[side]
          if wi >= 0:
            let gi = w.trackedGroundIndex(st[].wheelGround[wi])
            if gi >= 0 and w.arena.sims[gi].kind == btDynamic:
              let force = st[].axisX * bilateral[side]
              trackYawGroundAdd(st[].wheelGround[wi], st[].center, 2, force)
      for g in 0 ..< groundCount:
        let gi = int(w.arena.denseIndex(yc[].groundBodies[g]))
        let gp = emLivePose(w, gi)
        let gInvI = w.emLiveInvInertiaWorld(gi, gp.rot)
        let gInvMass = w.arena.states[gi].invMass
        for i in 0 .. 2:
          if not active[i]: continue
          for j in i .. 2:
            if not active[j]: continue
            mobility[i][j] += gInvMass * dot(yc[].groundForce[i][g], yc[].groundForce[j][g]) +
              dot(yc[].groundTorque[i][g], gInvI * yc[].groundTorque[j][g])

    var beltMobility: array[2, T]
    if active[2]:
      for side in 0 .. 1:
        let c = unsafeAddr v.tracks[side]
        beltMobility[side] = bilateral[side] * bilateral[side] * c[].sprocketRadius *
                             c[].sprocketRadius / c[].beltInertia
        let free = if c[].side > 0: v.controls.freeLeft else: v.controls.freeRight
        if free:
          mobility[2][2] += beltMobility[side]

    var a: array[3, array[4, T]]
    for i in 0 .. 2:
      if active[i]:
        for j in 0 .. 2:
          if active[j]:
            let mij = if i <= j: mobility[i][j] else: mobility[j][i]
            a[i][j] = (if i == j: T(1) else: T(0)) + h * coeff[i] * mij
        a[i][3] = -coeff[i] * (modal[i] - gfilt[i])
      else:
        a[i][i] = T(1)

    var saved = a
    lam = solveYawSystem(a)
    if active[2]:
      var factors: array[2, T]
      for iteration in 0 ..< 3:
        var changed = false
        for side in 0 .. 1:
          let c = unsafeAddr v.tracks[side]
          let st = unsafeAddr v.states[side]
          let left = c[].side > 0
          let free = if left: v.controls.freeLeft else: v.controls.freeRight
          if free: continue
          let cmd = if left: v.controls.speedLeft else: v.controls.speedRight
          let brake = if left: v.controls.brakeLeft else: v.controls.brakeRight
          let r = c[].sprocketRadius
          let bi = c[].beltInertia
          let fx = st[].fx + lam[2] * bilateral[side]
          var motor = fx * r + c[].servoGain * bi * (cmd / r - st[].omega) / h
          motor *= T(1) - brake
          var cap = c[].maxTorque
          let powerSpeed = max(abs(st[].omega), abs(st[].omega + h * (motor - fx * r) / bi))
          if c[].maxPower <= T(0):
            cap = T(0)
          elif powerSpeed > T(0):
            cap = min(cap, c[].maxPower / powerSpeed)
          let factor = if abs(motor) > cap: T(1) else: brake
          if factor > factors[side]:
            factors[side] = factor
            changed = true
        if not changed: break
        a = saved
        for side in 0 .. 1:
          a[2][2] += h * coeff[2] * factors[side] * beltMobility[side]
        lam = solveYawSystem(a)

    for side in 0 .. 1:
      let st = addr v.states[side]
      if active[side]:
        let sc = unsafeAddr yc[].scratch[side]
        for k in 0 ..< st[].ring.n:
          let point = st[].center + st[].axisX * sc[].x[k]
          let fy = lam[side] * sc[].basis[k]
          let force = st[].axisY * fy
          fDamp = fDamp + force
          tDamp = tDamp + cross(point - pos, force)
          groundDamp += w.addTrackedReaction(st[], int(sc[].wheel[k]), point, pos, force, h)
          let contribution = dot(point - pos, st[].axisX) * fy
          st[].fy += fy
          st[].mz += contribution
          st[].yawDamperTorque += contribution
      if active[2]:
        let fx = lam[2] * bilateral[side]
        let force = st[].axisX * fx
        fDamp = fDamp + force
        tDamp = tDamp + cross(st[].center - pos, force)
        groundDamp += w.addTrackedReaction(st[], centerWheel[side], st[].center, pos, force, h)
        let contribution = -dot(st[].center - pos, st[].axisY) * fx
        st[].fx += fx
        st[].dampX += fx
        st[].mz += contribution
        st[].yawDamperTorque += contribution

  for side in 0 .. 1:
    if active[side]:
      updateYawFilter(yc[].filters[side].lateral, modal[side], h, v.tracks[side].damperTauF)
    else:
      yc[].filters[side].lateral = T(0)
  if active[2]:
    let tauF = T(0.5) * (v.tracks[0].damperTauF + v.tracks[1].damperTauF)
    updateYawFilter(yc[].filters[0].longitudinal, modal[2], h, tauF)
  else:
    yc[].filters[0].longitudinal = T(0)
  yc[].filters[1].longitudinal = T(0)
