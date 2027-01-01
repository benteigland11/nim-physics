## Build Slice 84: skid-steer tracked vehicles. Included by world.nim.

template bookTrackedWork(vehicle: untyped; field: untyped; corr: int; legacyExpr, rawExpr: untyped) =
  ## Continuous vehicles use compensated accumulation; legacy keeps its original addition.
  if vehicle.yawControl.soilResponseCode == 0'u8:
    addCompensatedTrackEnergy(vehicle.ledger.field, vehicle.yawControl.ledgerCorrection[corr], float64(rawExpr))
  else:
    vehicle.ledger.field += legacyExpr

func trackedGroundIndex[T: SomeFloat](w: PhysicsWorld[T]; body: BodyHandle): int {.inline.} =
  int(w.arena.denseIndex(body))

func trackedGroundVelocity[T: SomeFloat](w: PhysicsWorld[T]; body: BodyHandle; point: Vec3[T]): Vec3[T] {.inline.} =
  let gi = w.trackedGroundIndex(body)
  if gi >= 0 and (w.arena.sims[gi].kind == btDynamic or w.arena.sims[gi].kind == btKinematic):
    let gp = emLivePose(w, gi)
    result = w.arena.states[gi].linVel + cross(w.arena.states[gi].angVel, point - gp.pos)

func trackedBeltEnergy[T: SomeFloat](v: TrackedVehicle[T]): float64 =
  for side in 0 .. 1:
    result += 0.5 * float64(v.tracks[side].beltInertia) * float64(v.states[side].omega) * float64(v.states[side].omega)

func updateTrackedLedgerTotals[T: SomeFloat](v: var TrackedVehicle[T]; ke: float64) =
  let shear = trackedShearEnergy(v)
  let belt = trackedBeltEnergy(v)
  v.ledger.deltaKEChassis = T(ke - v.ledger.initialKE)
  v.ledger.deltaUShear = T(shear - v.ledger.initialShear)
  v.ledger.deltaKEBelt = T(belt - v.ledger.initialBeltKE)
  v.ledger.lastKE = ke
  v.ledger.lastShear = shear
  v.ledger.residual = trackedLedgerResidual(v.ledger)
  v.ledger.transferred = trackedLedgerEnergyFlow(v.ledger)

func validateTrackedVehicle*[T: SomeFloat](v: TrackedVehicle[T]): string =
  for side in 0 .. 1:
    let c = unsafeAddr v.tracks[side]
    if c[].side != 1 and c[].side != -1: return "track side must be +1 or -1"
    if c[].roadWheels.len == 0: return "track needs road wheels"
    let vals = [c[].restLength, c[].springK, c[].bumpDamp, c[].reboundDamp, c[].wheelRadius,
      c[].patchLength, c[].width, c[].pitch, c[].sprocketRadius, c[].beltInertia,
      c[].maxTorque, c[].maxPower, c[].maxBrakeTorque, c[].servoGain, c[].damperZeta,
      c[].damperTauF, c[].suspDirLocal.x, c[].suspDirLocal.y, c[].suspDirLocal.z]
    for x in vals:
      if not isFiniteBits(x) or abs(float64(x)) > 1e30: return "nonfinite track configuration"
    if c[].restLength <= T(0) or c[].wheelRadius <= T(0) or c[].patchLength <= T(0) or
       c[].width <= T(0) or c[].pitch <= T(0) or c[].sprocketRadius <= T(0) or
       c[].beltInertia <= T(0) or lengthSq(c[].suspDirLocal) <= T(0):
      return "track dimensions and belt inertia must be positive"
    if c[].springK < T(0) or c[].bumpDamp < T(0) or c[].reboundDamp < T(0) or
       c[].maxTorque < T(0) or c[].maxPower < T(0) or c[].maxBrakeTorque < T(0) or
       c[].servoGain < T(0) or c[].damperZeta < T(0) or c[].damperTauF < T(0):
      return "track coefficients must be nonnegative"
    if c[].patchLength / c[].pitch > T(10000): return "too many shoes"
    for p in c[].roadWheels:
      if not isFiniteBits(p.x) or not isFiniteBits(p.y) or not isFiniteBits(p.z):
        return "nonfinite road-wheel hardpoint"
  let sv = [v.soil.c, v.soil.phi, v.soil.kShear, v.soilParams.kc, v.soilParams.kPhi, v.soilParams.n]
  for x in sv:
    if not isFiniteBits(x): return "nonfinite soil"
  if v.soil.c < T(0) or v.soil.kShear <= T(0) or v.soil.phi < T(0) or v.soil.phi >= T(0.5 * PI):
    return "invalid shear law"
  if not v.firm and (v.soilParams.kc < T(0) or v.soilParams.kPhi < T(0) or v.soilParams.n <= T(0) or
     (v.soilParams.kc + v.soilParams.kPhi) <= T(0)):
    return "invalid Bekker soil"
  ""

proc addTrackedVehicle*[T: SomeFloat](w: var PhysicsWorld[T]; v: TrackedVehicle[T]): int32 =
  ## Registers a tracked vehicle and allocates all wheel and shoe buffers.
  let di = int(w.arena.denseIndex(v.chassis))
  if di < 0 or w.arena.sims[di].kind != btDynamic:
    raise newException(ValueError, "addTrackedVehicle: chassis must be a dynamic body")
  let err = validateTrackedVehicle(v)
  if err.len > 0:
    raise newException(ValueError, "addTrackedVehicle: " & err)
  if v.yawControl.soilResponseCode > 1'u8:
    raise newException(ValueError, "addTrackedVehicle: unknown track soil response")
  if not isFiniteBits(v.yawControl.yawDamperZeta) or v.yawControl.yawDamperZeta < T(0):
    raise newException(ValueError, "addTrackedVehicle: yaw damping must be finite and nonnegative")
  var nv = v
  for side in 0 .. 1:
    var c = addr nv.tracks[side]
    if c[].damperTauF == T(0):
      c[].damperTauF = T(0.5)
      if c[].damperZeta == T(0):
        c[].damperZeta = T(0.5)
    let nw = c[].roadWheels.len
    var st = TrackState[T](
      ring: initShoeRing(c[].patchLength, c[].width, c[].pitch),
      hp: initHighPass(c[].damperTauF),
      wheelComp: newSeq[T](nw), wheelCompVel: newSeq[T](nw), wheelLoad: newSeq[T](nw),
      wheelContact: newSeq[bool](nw), wheelGround: newSeq[BodyHandle](nw),
      wheelPoint: newSeq[Vec3[T]](nw), wheelNormal: newSeq[Vec3[T]](nw),
      reactionF: newSeq[Vec3[T]](nw), reactionT: newSeq[Vec3[T]](nw))
    for i in 0 ..< nw: st.wheelGround[i] = InvalidBodyHandle
    st.shoePressure = newSeq[T](st.ring.n)
    nv.states[side] = move(st)
  var yc = TrackedYawControl[T](soilResponseCode: v.yawControl.soilResponseCode,
                                yawDamperZeta: v.yawControl.yawDamperZeta,
                                yawDampingConfigured: true)
  if yc.soilResponseCode == 1'u8:
    yc.yawDamperZeta = T(0.5)
  elif not v.yawControl.yawDampingConfigured and yc.yawDamperZeta == T(0):
    yc.yawDamperZeta = T(0.5)
  nv.yawControl = move(yc)
  allocateTrackedYawBuffers(nv)
  let ke = trackedKineticEnergy(w.arena, di)
  nv.ledger = TrackedLedger[T](initialKE: ke, lastKE: ke, initialized: true,
    initialBeltKE: trackedBeltEnergy(nv))
  result = int32(w.trackedSystem.vehicles.len)
  w.trackedSystem.vehicles.add(move(nv))

func crawlerRideHeight*[T: SomeFloat](): T =
  ## Chassis-centre height above flat ground at static equilibrium for makeCrawler.
  T(0.28) + T(0.30) - T(0.06) + T(0.10)

proc makeCrawler*[T: SomeFloat](w: var PhysicsWorld[T]; pos: Vec3[T]; mass, length, gauge, width: T;
                               soil: SoilParams[T]): int32 =
  ## Ready-made crawler with six road wheels per side. pos is the chassis centre.
  ## The shoe law is the elastoplastic bristle (plasticShearStep); keep soil kShear/length
  ## <= 0.01 for turning moments within 1 % of Wong-Chiang (Note 340).
  if not isFiniteBits(mass) or mass <= T(0) or not isFiniteBits(length) or length <= T(0) or
     not isFiniteBits(gauge) or gauge <= T(0) or not isFiniteBits(width) or width <= T(0):
    raise newException(ValueError, "makeCrawler: mass and dimensions must be positive")
  let halfExt = vec3(T(0.5) * length + T(0.15), T(0.35), T(0.5) * (gauge + width))
  var def = defaultBodyDef[T](boxShape(halfExt), btDynamic, pos = pos, mass = mass)
  def.linDamping = T(0)
  def.angDamping = T(0)
  let chassis = w.createBody(def)
  var v = TrackedVehicle[T](chassis: chassis, soilParams: soil)
  v.soil = ShoeLaw[T](c: soil.c, phi: soil.phi, kShear: soil.kShear)
  const wheels = 6
  let mw = mass / T(2 * wheels)
  let k = mw * T(9.81) / T(0.06)
  let damp = T(2) * T(1.0) * sqrt(k * mw)
  let r = T(0.30)
  for side in 0 .. 1:
    let sgnSide = if side == 0: 1'i8 else: -1'i8
    var hps = newSeq[Vec3[T]](wheels)
    for i in 0 ..< wheels:
      let x = length * (T(0.48) - T(0.96) * T(i) / T(wheels - 1))
      hps[i] = vec3(x, T(-0.10), -T(sgnSide) * T(0.5) * gauge)
    let weightHalf = T(0.5) * mass * T(9.81)
    v.tracks[side] = TrackConfig[T](
      side: sgnSide, roadWheels: move(hps), suspDirLocal: vec3(T(0), T(-1), T(0)),
      restLength: T(0.30), springK: k, bumpDamp: damp, reboundDamp: damp, wheelRadius: T(0.28),
      patchLength: length, width: width, pitch: length / T(20),
      sprocketRadius: r, beltInertia: T(60) * mass / T(11000),
      maxTorque: T(1.5) * weightHalf * r,
      maxPower: max(T(15000) * mass / T(11000), T(2.0) * mass * T(9.81) * T(4)),
      maxBrakeTorque: T(2.0) * weightHalf * r,
      servoGain: T(1), damperZeta: T(0.5), damperTauF: T(0.5))
  w.addTrackedVehicle(v)

func trackedSoilResponse*[T: SomeFloat](w: PhysicsWorld[T]; idx: int32): TrackSoilResponse =
  if idx < 0 or int(idx) >= w.trackedSystem.vehicles.len:
    raise newException(ValueError, "trackedSoilResponse: invalid vehicle index")
  TrackSoilResponse(w.trackedSystem.vehicles[int(idx)].yawControl.soilResponseCode)

proc setTrackedSoilResponse*[T: SomeFloat](w: var PhysicsWorld[T]; idx: int32;
    mode: TrackSoilResponse; yawDamperZeta: T = T(0.5)) =
  ## Select continuous or legacy track transport (before the first step) and set yaw damping.
  if idx < 0 or int(idx) >= w.trackedSystem.vehicles.len:
    raise newException(ValueError, "setTrackedSoilResponse: invalid vehicle index")
  var modeByte: int
  when sizeof(mode) == 1:
    modeByte = int(cast[uint8](mode))
  elif sizeof(mode) == 2:
    modeByte = int(cast[uint16](mode))
  elif sizeof(mode) == 4:
    modeByte = int(cast[uint32](mode))
  else:
    modeByte = int(cast[int64](mode))
  if modeByte != 0 and modeByte != 1:
    raise newException(ValueError, "setTrackedSoilResponse: unknown track soil response")
  if not isFiniteBits(yawDamperZeta) or yawDamperZeta < T(0):
    raise newException(ValueError, "setTrackedSoilResponse: yaw damping must be finite and nonnegative")
  let v = addr w.trackedSystem.vehicles[int(idx)]
  let c = addr v[].yawControl
  let code = uint8(modeByte)
  if code != c[].soilResponseCode and c[].hasAdvanced:
    raise newException(ValueError, "setTrackedSoilResponse: transport mode cannot change after the first step")
  let zeta = if code == 1'u8: T(0.5) else: yawDamperZeta
  let changed = code != c[].soilResponseCode or zeta != c[].yawDamperZeta or not c[].yawDampingConfigured
  if code != c[].soilResponseCode:
    c[].filters = default(array[2, YawDamper[T]])
    c[].ledgerCorrection = default(array[11, float64])
  if code == 1'u8:
    c[].filters = default(array[2, YawDamper[T]])
    c[].ledgerCorrection = default(array[11, float64])
  elif zeta == T(0):
    c[].filters = default(array[2, YawDamper[T]])
  c[].soilResponseCode = code
  c[].yawDamperZeta = zeta
  c[].yawDampingConfigured = true
  if changed:
    let di = int(w.arena.denseIndex(v[].chassis))
    if di >= 0: w.wakeIslandOf(di)

proc setTrackedFirmGround*[T: SomeFloat](w: var PhysicsWorld[T]; idx: int32; mu: T; kShear: T = T(0.025)) =
  ## Switch to cohesionless firm ground: no sinkage and no compaction resistance.
  if idx < 0 or int(idx) >= w.trackedSystem.vehicles.len: return
  if not isFiniteBits(mu) or mu < T(0) or not isFiniteBits(kShear) or kShear <= T(0):
    raise newException(ValueError, "setTrackedFirmGround: invalid friction or shear modulus")
  let v = addr w.trackedSystem.vehicles[int(idx)]
  let before = trackedShearEnergy(v[])
  v[].firm = true
  v[].soil = firmShoeLaw(mu, kShear)
  let after = trackedShearEnergy(v[])
  bookTrackedWork(v[], pressureWork, 0, (T(after - before)), (after - before))
  v[].ledger.deltaUShear = T(after - v[].ledger.initialShear)
  v[].ledger.lastShear = after
  v[].ledger.residual = trackedLedgerResidual(v[].ledger)
  v[].ledger.transferred = trackedLedgerEnergyFlow(v[].ledger)

proc setTrackedControls*[T: SomeFloat](w: var PhysicsWorld[T]; idx: int32; c: TrackedControls[T]) =
  if idx < 0 or int(idx) >= w.trackedSystem.vehicles.len: return
  for x in [c.speedLeft, c.speedRight, c.brakeLeft, c.brakeRight]:
    if not isFiniteBits(x):
      raise newException(ValueError, "setTrackedControls: nonfinite control")
  var nc = c
  nc.brakeLeft = clamp(nc.brakeLeft, T(0), T(1))
  nc.brakeRight = clamp(nc.brakeRight, T(0), T(1))
  let v = addr w.trackedSystem.vehicles[int(idx)]
  let changed = v[].controls != nc
  v[].controls = nc
  let di = int(w.arena.denseIndex(v[].chassis))
  if di >= 0 and w.arena.isSleeping(di) and
     (changed or abs(nc.speedLeft) > T(1e-6) or abs(nc.speedRight) > T(1e-6)):
    w.wakeIslandOf(di)

func trackedState*[T: SomeFloat](w: PhysicsWorld[T]; idx: int32): TrackedReport[T] =
  if idx < 0 or int(idx) >= w.trackedSystem.vehicles.len: return
  let v = unsafeAddr w.trackedSystem.vehicles[int(idx)]
  let di = int(w.arena.denseIndex(v[].chassis))
  result.ledger = v[].ledger
  if di < 0: return
  let pose = emLivePose(w, di)
  let fwd = rotate(pose.rot, vec3(T(1), T(0), T(0)))
  result.position = pose.pos
  result.linearVelocity = w.arena.states[di].linVel
  result.angularVelocity = w.arena.states[di].angVel
  result.speed = dot(result.linearVelocity, fwd)
  result.yawRate = result.angularVelocity.y
  result.pitch = arcsin(clamp(fwd.y, T(-1), T(1)))
  result.yaw = arctan2(-fwd.z, fwd.x)
  for side in 0 .. 1:
    let c = unsafeAddr v[].tracks[side]
    let st = unsafeAddr v[].states[side]
    var contacts = 0
    for i in 0 ..< st[].wheelContact.len:
      if st[].wheelContact[i]: inc contacts
    var ground = result.speed
    if st[].normalLoad > T(0):
      let vh = result.linearVelocity + cross(result.angularVelocity, st[].center - pose.pos)
      ground = dot(vh, st[].axisX)
      for i in 0 ..< st[].wheelContact.len:
        if st[].wheelContact[i]:
          ground -= dot(w.trackedGroundVelocity(st[].wheelGround[i], st[].center), st[].axisX)
          break
    result.tracks[side] = TrackReport[T](
      beltSpeed: st[].omega * c[].sprocketRadius, groundSpeed: ground, slip: st[].slip,
      normalLoad: st[].normalLoad, pitchMoment: st[].pitchMoment, sinkage: st[].sinkage,
      compactionForce: st[].compactionForce, fx: st[].fx, fy: st[].fy, mz: st[].mz, mzLateral: st[].mzLateral,
      yawDamperTorque: st[].yawDamperTorque,
      motorTorque: st[].motorTorque, brakeTorque: st[].brakeTorque, contacts: contacts)

func trackedCompactionYawMoment*[T: SomeFloat](w: PhysicsWorld[T]; idx: int32): T =
  ## Yaw moment (about the chassis centre, around each track's ground normal) of the
  ## compaction resistance applied at the track contact centres in the last substep.
  if idx < 0 or int(idx) >= w.trackedSystem.vehicles.len: return
  let v = unsafeAddr w.trackedSystem.vehicles[int(idx)]
  let di = int(w.arena.denseIndex(v[].chassis))
  if di < 0: return
  let pos = emLivePose(w, di).pos
  for side in 0 .. 1:
    let st = unsafeAddr v[].states[side]
    if st[].normalLoad <= T(0): continue
    let f = st[].axisX * st[].resistX + st[].axisY * st[].resistY
    result += dot(cross(st[].center - pos, f), st[].normal)

func trackedQuasiStatic*[T: SomeFloat](v: TrackedVehicle[T]; side: int; omegaYaw: T;
                                      lateral, longitudinal: T; samples: int = 80): tuple[fx, fy, mz: T] =
  ## Quasi-static integral of the steady shear path for a uniformly turning track.
  ## lateral and longitudinal are the chassis-centre velocities in the track frame.
  let c = unsafeAddr v.tracks[side]
  let st = unsafeAddr v.states[side]
  let L = c[].patchLength
  let vb = st[].omega * c[].sprocketRadius
  let ys = T(c[].side) * abs(c[].roadWheels[0].z)
  let steps = 160
  # Each sampled shoe starts at its trailing time and is integrated along the belt path.
  let direction = if vb >= T(0): T(1) else: T(-1)
  let speed = max(abs(vb), T(1e-6))
  for q in 0 ..< samples:
    let d = (T(q) + T(0.5)) * L / T(samples) # distance from the leading edge
    let dt = d / speed / T(steps)
    var shearX, shearY: T
    for j in 0 ..< steps:
      let dj = (T(j) + T(0.5)) * d / T(steps)
      let x = if direction > T(0): T(0.5) * L - dj else: -T(0.5) * L + dj
      let vhX = longitudinal - omegaYaw * ys
      let vhY = lateral + omegaYaw * x
      let nextShear = plasticShearStep(shearX, shearY, vhX - vb, vhY, dt, v.soil.kShear)
      shearX = nextShear.x
      shearY = nextShear.y
    let x = if direction > T(0): T(0.5) * L - d else: -T(0.5) * L + d
    let p = trapezoidPressure(st[].normalLoad, st[].pitchMoment, L, c[].width, x)
    let tau = shoeStress(v.soil, p, shearX, shearY)
    let area = c[].width * L / T(samples)
    result.fx += tau.tx * area
    result.fy += tau.ty * area
    result.mz += (x * tau.ty - ys * tau.tx) * area


func nearestTrackedWheel[T: SomeFloat](st: TrackState[T]; point: Vec3[T]): int {.inline.} =
  result = -1
  var best = T(Inf)
  for i in 0 ..< st.wheelContact.len:
    if st.wheelContact[i] and st.wheelLoad[i] > T(0):
      let d = lengthSq(st.wheelPoint[i] - point)
      if d < best:
        best = d
        result = i

func trackedShoePoint[T: SomeFloat](st: TrackState[T]; k: int): tuple[x: T, point: Vec3[T]] {.inline.} =
  let x = T(0.5) * st.ring.length - st.ring.shoeXFromFront(k)
  (x: x, point: st.center + st.axisX * x)

func trackedCellPoint[T: SomeFloat](v: TrackedVehicle[T]; side, k: int): tuple[x: T, point: Vec3[T]] {.inline.} =
  let st = unsafeAddr v.states[side]
  if v.yawControl.soilResponseCode == 0'u8:
    let x = v.yawControl.scratch[side].x[k]
    (x: x, point: st[].center + st[].axisX * x)
  else:
    trackedShoePoint(st[], k)

func trackedSlipAt[T: SomeFloat](w: PhysicsWorld[T]; st: TrackState[T]; wheel: int;
                                point, pos, linVel, angVel: Vec3[T]; belt: T): tuple[ux, uy: T] {.inline.} =
  # Physical velocity of the belt surface relative to the ground.
  var rel = (linVel + cross(angVel, point - pos)) - st.axisX * belt
  if wheel >= 0:
    rel = rel - w.trackedGroundVelocity(st.wheelGround[wheel], point)
  (ux: dot(rel, st.axisX), uy: dot(rel, st.axisY))

proc finishTrackedLedger[T: SomeFloat](w: var PhysicsWorld[T]) =
  ## Close the ledger over contact and other solver impulses after the tracked phase.
  for vi in 0 ..< w.trackedSystem.vehicles.len:
    let v = addr w.trackedSystem.vehicles[vi]
    let di = int(w.arena.denseIndex(v[].chassis))
    if di < 0: continue
    let ke = trackedKineticEnergy(w.arena, di)
    bookTrackedWork(v[], contactWork, 2, (T(ke - v[].ledger.lastKE)), (ke - v[].ledger.lastKE))
    updateTrackedLedgerTotals(v[], ke)

proc addTrackedReaction[T: SomeFloat](w: PhysicsWorld[T]; st: var TrackState[T]; wheel: int;
                                      point, pos, force: Vec3[T]; h: T): float64 =
  ## Accumulate equal-and-opposite ground force; return work done on a moving ground.
  if wheel < 0: return 0
  st.reactionF[wheel] = st.reactionF[wheel] - force
  st.reactionT[wheel] = st.reactionT[wheel] - cross(point - pos, force)
  let vg = w.trackedGroundVelocity(st.wheelGround[wheel], point)
  -float64(dot(force, vg)) * float64(h)

include ./world_tracked_yaw

proc stepTrackedSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances tracked vehicles by h. All buffers are allocated by addTrackedVehicle.
  if not w.trackedSystem.isActive() or h <= T(0): return

  for vi in 0 ..< w.trackedSystem.vehicles.len:
    let v = addr w.trackedSystem.vehicles[vi]
    let chassis = v[].chassis
    let di = int(w.arena.denseIndex(chassis))
    if di < 0 or w.arena.sims[di].kind != btDynamic: continue
    v[].yawControl.hasAdvanced = true

    let pose = emLivePose(w, di)
    let pos = pose.pos
    let rot = pose.rot
    var startV = w.arena.states[di].linVel
    var startA = w.arena.states[di].angVel
    let receivedExternal = not w.arena.isSleeping(di)

    if w.arena.isSleeping(di):
      var wake = abs(v[].controls.speedLeft) > T(1e-6) or abs(v[].controls.speedRight) > T(1e-6)
      for side in 0 .. 1:
        if abs(v[].states[side].omega * v[].tracks[side].sprocketRadius) > T(1e-3):
          wake = true
      if not wake:
        for side in 0 .. 1:
          let c = unsafeAddr v[].tracks[side]
          let dir = normalizeSafe(rotate(rot, c[].suspDirLocal))
          for i in 0 ..< c[].roadWheels.len:
            let hit = wheelRaycastNoAlloc(w, pos + rotate(rot, c[].roadWheels[i]),
              dir * (c[].restLength + c[].wheelRadius), T(1), chassis)
            if hit.hit:
              let gi = int(hit.denseIdx)
              if gi >= 0 and w.arena.sims[gi].kind in {btDynamic, btKinematic}:
                if w.arena.sims[gi].kind == btDynamic or
                   lengthSq(w.arena.states[gi].linVel) + lengthSq(w.arena.states[gi].angVel) > T(0):
                  wake = true
      if wake:
        # A sleeping body received no gravity this substep.
        let keSleep = trackedKineticEnergy(w.arena, di)
        bookTrackedWork(v[], contactWork, 2, (T(keSleep - v[].ledger.lastKE)), (keSleep - v[].ledger.lastKE))
        v[].ledger.lastKE = keSleep
        w.wakeIslandOf(di)
      else:
        let keSleep = trackedKineticEnergy(w.arena, di)
        bookTrackedWork(v[], contactWork, 2, (T(keSleep - v[].ledger.lastKE)), (keSleep - v[].ledger.lastKE))
        if keSleep != v[].ledger.lastKE:
          updateTrackedLedgerTotals(v[], keSleep)
        continue
    let linVel = w.arena.states[di].linVel
    let angVel = w.arena.states[di].angVel
    let chassisFwd = normalizeSafe(rotate(rot, vec3(T(1), T(0), T(0))))

    var fSusp = zeroVec3[T]()
    var tSusp = zeroVec3[T]()
    var fShear = zeroVec3[T]()
    var tShear = zeroVec3[T]()
    var fDamp = zeroVec3[T]()
    var tDamp = zeroVec3[T]()
    var fComp = zeroVec3[T]()
    var tComp = zeroVec3[T]()
    var fLeak = zeroVec3[T]()
    var tLeak = zeroVec3[T]()

    var omegaBefore: array[2, T]
    var groundShear, groundDamp, groundComp: float64

    let continuous = v[].yawControl.soilResponseCode == 0'u8
    template sprocketDrive(driveSide: int) =
      let side = driveSide
      let c = unsafeAddr v[].tracks[side]
      let st = addr v[].states[side]
      # 6. Hydrostatic sprocket drive and brake
      let r = c[].sprocketRadius
      let inertia = c[].beltInertia
      let isLeft = c[].side > 0
      let cmdSpeed = if isLeft: v[].controls.speedLeft else: v[].controls.speedRight
      let brake = if isLeft: v[].controls.brakeLeft else: v[].controls.brakeRight
      let free = if isLeft: v[].controls.freeLeft else: v[].controls.freeRight
      omegaBefore[side] = st[].omega
      var motor = T(0)
      if not free:
        let omegaCmd = cmdSpeed / r
        # Feed-forward compensation of the soil reaction removes steady speed droop.
        motor = st[].fx * r + c[].servoGain * inertia * (omegaCmd - st[].omega) / h
        motor *= T(1) - brake
        motor = clamp(motor, -c[].maxTorque, c[].maxTorque)
        if c[].maxPower <= T(0):
          motor = T(0)
        else:
          let powerSpeed = max(abs(st[].omega), abs(st[].omega + h * (motor - st[].fx*r) / inertia))
          # Do not impose a larger limit than required by the current or predicted speed.
          let checkSpeed = if motor * st[].omega >= T(0): powerSpeed else: abs(st[].omega)
          if checkSpeed > T(0):
            let powerTorque = c[].maxPower / checkSpeed
            motor = clamp(motor, -powerTorque, powerTorque)

      let predicted = st[].omega + h * (motor - st[].fx * r) / inertia
      let brakeCap = brake * c[].maxBrakeTorque
      var brakeTorque = T(0)
      var nextOmega = predicted
      if brakeCap > T(0):
        if abs(predicted) <= h * brakeCap / inertia:
          nextOmega = T(0)
          brakeTorque = predicted * inertia / h
        elif predicted > T(0):
          brakeTorque = brakeCap
          nextOmega = predicted - h * brakeCap / inertia
        else:
          brakeTorque = -brakeCap
          nextOmega = predicted + h * brakeCap / inertia
      st[].omega = nextOmega
      st[].angle += nextOmega * h
      st[].motorTorque = motor
      st[].brakeTorque = brakeTorque
      let midOmega = T(0.5) * (omegaBefore[side] + nextOmega)
      bookTrackedWork(v[], motorWork, 3, (motor * midOmega * h), (motor * midOmega * h))
      bookTrackedWork(v[], brakeWork, 4, (-brakeTorque * midOmega * h), (-brakeTorque * midOmega * h))


    for side in 0 .. 1:
      let c = unsafeAddr v[].tracks[side]
      let st = addr v[].states[side]
      var load = T(0)
      var pitchMom = T(0)
      var normalSum = zeroVec3[T]()
      var pointSum = zeroVec3[T]()
      var localCenter = zeroVec3[T]()
      let dir = normalizeSafe(rotate(rot, c[].suspDirLocal))
      let rayLen = c[].restLength + c[].wheelRadius

      for i in 0 ..< c[].roadWheels.len:
        localCenter = localCenter + c[].roadWheels[i]
      localCenter = localCenter / T(c[].roadWheels.len)

      # 1. Suspension and contact frame
      for i in 0 ..< c[].roadWheels.len:
        st[].reactionF[i] = zeroVec3[T]()
        st[].reactionT[i] = zeroVec3[T]()
        let wasContact = st[].wheelContact[i]
        let hpWorld = pos + rotate(rot, c[].roadWheels[i])
        let hit = wheelRaycastNoAlloc(w, hpWorld, dir * rayLen, T(1), chassis)
        if hit.hit:
          let hitDist = hit.fraction * rayLen
          let curLen = hitDist - c[].wheelRadius
          let comp = max(T(0), c[].restLength - curLen)
          let compVel = if wasContact: (comp - st[].wheelComp[i]) / h else: T(0)
          let force = max(T(0), suspensionSpringDamper(comp, compVel, c[].springK, c[].bumpDamp, c[].reboundDamp))
          let cosSlope = max(T(0), dot(-dir, hit.normal))
          let fz = force * cosSlope
          st[].wheelContact[i] = true
          st[].wheelComp[i] = comp
          st[].wheelCompVel[i] = compVel
          st[].wheelLoad[i] = fz
          st[].wheelGround[i] = hit.body
          st[].wheelPoint[i] = hit.point
          st[].wheelNormal[i] = hit.normal
          load += fz
          pitchMom += fz * (c[].roadWheels[i].x - localCenter.x)
          normalSum = normalSum + hit.normal * fz
          pointSum = pointSum + hit.point * fz
          let normalForce = hit.normal * fz
          fSusp = fSusp + normalForce
          tSusp = tSusp + cross(hit.point - pos, normalForce)
          discard w.addTrackedReaction(st[], i, hit.point, pos, normalForce, h)
        else:
          st[].wheelContact[i] = false
          st[].wheelComp[i] = T(0)
          st[].wheelCompVel[i] = T(0)
          st[].wheelLoad[i] = T(0)
          st[].wheelGround[i] = InvalidBodyHandle

      st[].normalLoad = load
      st[].pitchMoment = pitchMom
      st[].fx = T(0)
      st[].fy = T(0)
      st[].mz = T(0)
      st[].mzLateral = T(0)
      st[].yawDamperTorque = T(0)
      st[].dampX = T(0)
      st[].dampY = T(0)
      st[].resistX = T(0)
      st[].resistY = T(0)

      let beforePressure = trackedShearEnergy(v[])
      var afterPressure = beforePressure

      if load > T(1e-9) and lengthSq(normalSum) > T(0):
        let n = normalizeSafe(normalSum)
        let meanPoint = pointSum / load
        var ex = chassisFwd - n * dot(chassisFwd, n)
        if length(ex) > T(1e-6):
          ex = normalizeSafe(ex)
        else:
          var fallback = rotate(rot, vec3(T(0), T(1), T(0)))
          fallback = fallback - n * dot(fallback, n)
          ex = normalizeSafe(fallback)
        let ey = normalizeSafe(cross(n, ex))
        let anchor = pos + rotate(rot, localCenter)
        st[].normal = n
        st[].axisX = ex
        st[].axisY = ey
        st[].center = anchor + n * dot(meanPoint - anchor, n)

        # 2. Pressure, sinkage and compaction
        let L = st[].ring.length
        let b = st[].ring.width
        for k in 0 ..< st[].ring.n:
          let sp = trackedCellPoint(v[], side, k)
          st[].shoePressure[k] = trapezoidPressure(load, pitchMom, L, b, sp.x)
        afterPressure = trackedShearEnergy(v[])
        bookTrackedWork(v[], pressureWork, 0, (T(afterPressure - beforePressure)), (afterPressure - beforePressure))

        let peak = max(trapezoidPressure(load, pitchMom, L, b, -T(0.5)*L),
                       trapezoidPressure(load, pitchMom, L, b, T(0.5)*L))
        if v[].firm:
          st[].sinkage = T(0)
          st[].compactionForce = T(0)
        else:
          st[].sinkage = bekkerTrackSinkage(v[].soilParams, peak, b)
          st[].compactionForce = bekkerTrackCompaction(v[].soilParams, peak, b)

        let belt = st[].omega * c[].sprocketRadius
        let area = b * st[].ring.pitch
        var meanUx, meanUy, kT: T

        let tanPhiT = tan(v[].soil.phi)
        let kShearT = v[].soil.kShear
        let halfH = T(0.5) * h
        # 3 and 5. Slip and explicit shoe stresses
        for k in 0 ..< st[].ring.n:
          let sp = trackedCellPoint(v[], side, k)
          let wheel = nearestTrackedWheel(st[], sp.point)
          if v[].yawControl.soilResponseCode == 0'u8:
            v[].yawControl.scratch[side].wheel[k] = int32(wheel)
          let u = w.trackedSlipAt(st[], wheel, sp.point, pos, linVel, angVel, belt)
          meanUx += u.ux
          meanUy += u.uy
          let p = st[].shoePressure[k]
          # Continuous mode samples the stress at the substep midpoint of the
          # constant-slip bristle update; sampling the start-of-step shear lags
          # the fixed-cell transport by O(|u| h / K) (Note 353).
          var tau: tuple[tx, ty: T]
          if continuous:
            # Stress tm * z at the half-substep constant-slip bristle state.
            let jx0 = st[].ring.jx[k]
            let jy0 = st[].ring.jy[k]
            let tm = if p <= T(0): T(0) else: max(T(0), v[].soil.c + p * tanPhiT)
            var zx, zy = T(0)
            let jm0 = sqrt(jx0*jx0 + jy0*jy0)
            if jm0 > T(0):
              let f = (T(1) - exp(-jm0 / kShearT)) / jm0
              zx = jx0 * f
              zy = jy0 * f
            let us = sqrt(u.ux*u.ux + u.uy*u.uy)
            if us > T(0):
              let decay = exp(-us * halfH / kShearT)
              let grow = (T(1) - decay) / us
              zx = zx * decay + u.ux * grow
              zy = zy * decay + u.uy * grow
            tau = (tx: -tm * zx, ty: -tm * zy)
          else:
            tau = shoeStress(v[].soil, p, st[].ring.jx[k], st[].ring.jy[k])
          if continuous:
            v[].yawControl.cellTau[side][k] = vec3(tau.tx, tau.ty, T(0))
          let jm = sqrt(st[].ring.jx[k]*st[].ring.jx[k] + st[].ring.jy[k]*st[].ring.jy[k])
          kT += area * shoeTangentStiffness(v[].soil, p, jm)
          let sx = tau.tx * area
          let sy = if v[].plantedLateralScale == T(0): tau.ty * area
                   else: tau.ty * area * (T(1) + v[].plantedLateralScale)
          st[].fx += sx
          st[].fy += sy
          let lateral = dot(sp.point - pos, ey)
          st[].mz += dot(sp.point - pos, ex) * sy - lateral * sx
          st[].mzLateral += sp.x * sy
          let force = ex * sx + ey * sy
          fShear = fShear + force
          tShear = tShear + cross(sp.point - pos, force)
          groundShear += w.addTrackedReaction(st[], wheel, sp.point, pos, force, h)
          if v[].plantedLeak:
            let leak = force * T(0.01)
            fLeak = fLeak + leak
            tLeak = tLeak + cross(sp.point - pos, leak)

        # Second-order sub-cell moment of the lateral stress (Note 355). A
        # fixed cell applies its stress at the cell centre; a linear sub-cell
        # profile with MC-limited slope s carries the extra moment area*s*dx/12,
        # applied as a force couple at the cell faces and booked in the ledger.
        v[].yawControl.subcellCouple[side] = T(0)
        if continuous and st[].ring.n >= 2:
          let n = st[].ring.n
          let ct = addr v[].yawControl.cellTau[side]
          let dxk = v[].yawControl.scratch[side].x[1] - v[].yawControl.scratch[side].x[0]
          var slopeSum = T(0)
          var prev = if belt > T(0): T(0) else: ct[][0].y
          var cur = ct[][0].y
          for k in 0 ..< n:
            let nxt = if k < n-1: ct[][k+1].y elif belt < T(0): T(0) else: cur
            slopeSum += mcSlope(prev, cur, nxt)
            prev = cur
            cur = nxt
          if slopeSum != T(0):
            # Sum of per-cell couples area*s*dx/12, applied as one couple at the
            # contact centre (same ground body as the shear damper).
            let Fc = area * slopeSum / T(12)
            v[].yawControl.subcellCouple[side] = Fc
            let pp = st[].center + ex * (T(0.5) * dxk)
            let pm = st[].center - ex * (T(0.5) * dxk)
            let fp = ey * Fc
            tShear = tShear + cross(pp - pos, fp) - cross(pm - pos, fp)
            st[].mz += Fc * dxk
            st[].mzLateral += Fc * dxk
            let cw = nearestTrackedWheel(st[], st[].center)
            groundShear += w.addTrackedReaction(st[], cw, pp, pos, fp, h)
            groundShear += w.addTrackedReaction(st[], cw, pm, pos, -fp, h)
        meanUx /= T(st[].ring.n)
        meanUy /= T(st[].ring.n)

        # 4. High-pass shear damper
        let r = c[].sprocketRadius
        let inertia = c[].beltInertia
        if kT > T(0):
          let invEff = r * r / inertia + T(2) * w.arena.states[di].invMass
          let mEff = T(1) / invEff
          let omegaD = sqrt(kT / mEff)
          let zetaEff = highPassGuardZeta(c[].damperZeta, omegaD, h)
          let cd = T(2) * zetaEff * sqrt(kT * mEff)
          # u is belt-surface velocity relative to ground; force on the hull opposes it.
          st[].dampX = -cd * (meanUx - st[].hp.ufx)
          st[].dampY = -cd * (meanUy - st[].hp.ufy)
        st[].hp.updateHighPass(meanUx, meanUy, h, c[].damperTauF)

        let centerWheel = nearestTrackedWheel(st[], st[].center)
        let damperForce = ex * st[].dampX + ey * st[].dampY
        fDamp = fDamp + damperForce
        tDamp = tDamp + cross(st[].center - pos, damperForce)
        groundDamp += w.addTrackedReaction(st[], centerWheel, st[].center, pos, damperForce, h)

        let vg = w.trackedGroundVelocity(st[].wheelGround[centerWheel], st[].center)
        let vc = linVel + cross(angVel, st[].center - pos) - vg
        let vcx = dot(vc, ex)
        let vcy = dot(vc, ey)
        let speed = sqrt(vcx*vcx + vcy*vcy)
        if speed > T(0) and st[].compactionForce > T(0):
          let f = -st[].compactionForce * tanh(speed / T(0.05)) / speed
          st[].resistX = f * vcx
          st[].resistY = f * vcy
          let compForce = ex * st[].resistX + ey * st[].resistY
          fComp = fComp + compForce
          tComp = tComp + cross(st[].center - pos, compForce)
          groundComp += w.addTrackedReaction(st[], centerWheel, st[].center, pos, compForce, h)

        st[].fx += st[].dampX
        st[].fy += st[].dampY
        st[].mz += dot(st[].center - pos, ex) * st[].dampY - dot(st[].center - pos, ey) * st[].dampX
      else:
        # Release stored shear when the track leaves the ground.
        var released = 0.0
        for k in 0 ..< st[].ring.n:
          let j = sqrt(st[].ring.jx[k]*st[].ring.jx[k] + st[].ring.jy[k]*st[].ring.jy[k])
          released += float64(st[].ring.width * st[].ring.pitch *
                              trackedElasticShearEnergy(v[].soil, st[].shoePressure[k], j))
        bookTrackedWork(v[], exitDissipation, 1, (T(released)), (released))
        for k in 0 ..< st[].ring.n:
          st[].ring.jx[k] = T(0)
          st[].ring.jy[k] = T(0)
          st[].shoePressure[k] = T(0)
        st[].normalLoad = T(0)
        st[].pitchMoment = T(0)
        st[].sinkage = T(0)
        st[].compactionForce = T(0)
        st[].hp.ufx = T(0)
        st[].hp.ufy = T(0)
        if continuous:
          st[].yawDamperTorque = T(0)
          v[].yawControl.filters[side].lateral = T(0)
          v[].yawControl.filters[0].longitudinal = T(0)

      if not continuous:
        sprocketDrive(side)

    if continuous:
      if v[].yawControl.yawDamperZeta > T(0):
        applyTrackedYawDamping(w, v[], di, pos, rot, linVel, angVel, h, fDamp, tDamp, groundDamp)
      for driveSide in 0 .. 1:
        sprocketDrive(driveSide)

    # Apply chassis impulses
    let totalF = fSusp + fShear + fDamp + fComp + fLeak
    let totalT = tSusp + tShear + tDamp + tComp + tLeak
    if lengthSq(totalF) > T(0):
      w.arena.states[di].linVel = w.arena.states[di].linVel + totalF * (w.arena.states[di].invMass * h)
    if lengthSq(totalT) > T(0):
      let invI = w.emLiveInvInertiaWorld(di, rot)
      w.arena.states[di].angVel = w.arena.states[di].angVel + (invI * totalT) * h

    let postV = w.arena.states[di].linVel
    let postA = w.arena.states[di].angVel
    # Average over the complete substep, including gravity and external impulses.
    # In steady motion this is the travel velocity even under a drawbar load.
    var externalF = zeroVec3[T]()
    var externalTorque = zeroVec3[T]()
    if receivedExternal:
      let sim0 = unsafeAddr w.arena.sims[di]
      externalF = sim0[].force
      if w.arena.states[di].invMass > T(0):
        externalF = externalF + w.cfg.gravity * (sim0[].gravityScale / w.arena.states[di].invMass)
      externalTorque = sim0[].torque
      startV = linVel - (w.cfg.gravity * sim0[].gravityScale +
                         sim0[].force * w.arena.states[di].invMass) * h
      if lengthSq(externalTorque) > T(0):
        startA = angVel - (sim0[].invInertiaWorld * externalTorque) * h
      let startKE = trackedKineticEnergyOf(w.arena, di, startV, startA)
      bookTrackedWork(v[], contactWork, 2, (T(startKE - v[].ledger.lastKE)), (startKE - v[].ledger.lastKE))

    let midV = (startV + postV) * T(0.5)
    let midA = (startA + postA) * T(0.5)
    if receivedExternal:
      bookTrackedWork(v[], externalGravityWork, 5, (T(float64(h) * (float64(dot(externalF, midV)) + float64(dot(externalTorque, midA))))), (float64(h) * (float64(dot(externalF, midV)) + float64(dot(externalTorque, midA)))))

    template mechanicalWork(f, tq: Vec3[T]): float64 =
      float64(h) * (float64(dot(f, midV)) + float64(dot(tq, midA)))

    bookTrackedWork(v[], suspensionWork, 6, (T(mechanicalWork(fSusp, tSusp))), (mechanicalWork(fSusp, tSusp)))

    var beltDampWork = 0.0
    for side in 0 .. 1:
      let c = unsafeAddr v[].tracks[side]
      let st = unsafeAddr v[].states[side]
      let midOmega = T(0.5) * (omegaBefore[side] + st[].omega)
      beltDampWork -= float64(st[].dampX * c[].sprocketRadius * midOmega * h)

    bookTrackedWork(v[], damperDissipation, 7, (T(-(mechanicalWork(fDamp, tDamp) + beltDampWork + groundDamp))), (-(mechanicalWork(fDamp, tDamp) + beltDampWork + groundDamp)))
    bookTrackedWork(v[], compactionWork, 8, (T(-(mechanicalWork(fComp, tComp) + groundComp))), (-(mechanicalWork(fComp, tComp) + groundComp)))
    bookTrackedWork(v[], groundWork, 9, (T(groundShear + groundDamp + groundComp)), (groundShear + groundDamp + groundComp))

    # Newton-III reactions on dynamic ground bodies, after both tracks are evaluated.
    for side in 0 .. 1:
      let st = addr v[].states[side]
      for i in 0 ..< st[].reactionF.len:
        if not st[].wheelContact[i]: continue
        let gi = int(w.arena.denseIndex(st[].wheelGround[i]))
        if gi < 0 or w.arena.sims[gi].kind != btDynamic: continue
        let rf = st[].reactionF[i]
        let rt = st[].reactionT[i]
        if lengthSq(rf) > T(0) or lengthSq(rt) > T(0):
          if w.arena.isSleeping(gi): w.wakeIslandOf(gi)
          let gp = emLivePose(w, gi)
          let torque = rt + cross(pos - gp.pos, rf)
          w.arena.states[gi].linVel = w.arena.states[gi].linVel + rf * (w.arena.states[gi].invMass * h)
          let invG = w.emLiveInvInertiaWorld(gi, gp.rot)
          w.arena.states[gi].angVel = w.arena.states[gi].angVel + (invG * torque) * h

    # Dynamic ground changes velocity when the reactions are applied. Shear slip
    # below uses that updated velocity, so the continuous ledger books the shear
    # ground work at the same velocity. Static and kinematic ground are unchanged.
    var correctDynamicGround = false
    if continuous:
      for side in 0 .. 1:
        let st = unsafeAddr v[].states[side]
        if st[].normalLoad > T(0):
          for i in 0 ..< st[].wheelContact.len:
            if st[].wheelContact[i]:
              let gi = int(w.arena.denseIndex(st[].wheelGround[i]))
              if gi >= 0 and w.arena.sims[gi].kind == btDynamic:
                correctDynamicGround = true
    var correctedGroundShear = 0.0

    # 7. Shear update with the full-substep mean velocities, then belt advection
    for side in 0 .. 1:
      let c = unsafeAddr v[].tracks[side]
      let st = addr v[].states[side]
      let belt = st[].omega * c[].sprocketRadius
      if st[].normalLoad > T(0):
        let area = st[].ring.width * st[].ring.pitch
        var slipDiss = 0.0
        for k in 0 ..< st[].ring.n:
          let sp = trackedCellPoint(v[], side, k)
          let wheel = if v[].yawControl.soilResponseCode == 0'u8:
              int(v[].yawControl.scratch[side].wheel[k])
            else: nearestTrackedWheel(st[], sp.point)
          let u = w.trackedSlipAt(st[], wheel, sp.point, pos, midV, midA, T(0.5) * (omegaBefore[side] + st[].omega) * c[].sprocketRadius)
          let p = st[].shoePressure[k]
          let oldX = st[].ring.jx[k]
          let oldY = st[].ring.jy[k]
          let tau = if continuous:
              (tx: v[].yawControl.cellTau[side][k].x, ty: v[].yawControl.cellTau[side][k].y)
            else: shoeStress(v[].soil, p, oldX, oldY)
          let nextShear = plasticShearStep(oldX, oldY, u.ux, u.uy, h, v[].soil.kShear)
          st[].ring.jx[k] = nextShear.x
          st[].ring.jy[k] = nextShear.y
          # Work is done over the actual relative travel, including plastic sliding.
          let dx = u.ux * h
          let dy = u.uy * h
          let relaxing = if c[].side > 0: v[].controls.freeLeft else: v[].controls.freeRight
          if relaxing and c[].damperZeta > T(0):
            # Soil stress relaxes after the drive is disengaged.
            st[].ring.jx[k] *= exp(-h / T(0.15))
            st[].ring.jy[k] *= exp(-h / T(0.15))
          let oldJ = sqrt(oldX*oldX + oldY*oldY)
          let newJ = sqrt(st[].ring.jx[k]*st[].ring.jx[k] + st[].ring.jy[k]*st[].ring.jy[k])
          let dU = trackedElasticShearEnergy(v[].soil, p, newJ) - trackedElasticShearEnergy(v[].soil, p, oldJ)
          if correctDynamicGround and wheel >= 0:
            let sx = tau.tx * area
            let sy = if v[].plantedLateralScale == T(0): tau.ty * area
                     else: tau.ty * area * (T(1) + v[].plantedLateralScale)
            let force = st[].axisX * sx + st[].axisY * sy
            let vg = w.trackedGroundVelocity(st[].wheelGround[wheel], sp.point)
            correctedGroundShear += -float64(dot(force, vg)) * float64(h)
          slipDiss += float64(area * (-(tau.tx*dx + tau.ty*dy) - dU))
        if continuous and v[].yawControl.subcellCouple[side] != T(0):
          # Work of the sub-cell moment couple over the same mid-step slip.
          let Fc = v[].yawControl.subcellCouple[side]
          let dxk = v[].yawControl.scratch[side].x[1] - v[].yawControl.scratch[side].x[0]
          let cw = nearestTrackedWheel(st[], st[].center)
          let pp = st[].center + st[].axisX * (T(0.5) * dxk)
          let pm = st[].center - st[].axisX * (T(0.5) * dxk)
          let mb = T(0.5) * (omegaBefore[side] + st[].omega) * c[].sprocketRadius
          let up = w.trackedSlipAt(st[], cw, pp, pos, midV, midA, mb)
          let um = w.trackedSlipAt(st[], cw, pm, pos, midV, midA, mb)
          slipDiss += float64(-(Fc * (up.uy - um.uy)) * h)
          if correctDynamicGround and cw >= 0:
            let fp = st[].axisY * Fc
            let vgp = w.trackedGroundVelocity(st[].wheelGround[cw], pp)
            let vgm = w.trackedGroundVelocity(st[].wheelGround[cw], pm)
            correctedGroundShear += -float64(dot(fp, vgp) - dot(fp, vgm)) * float64(h)
        bookTrackedWork(v[], slipDissipation, 10, (T(slipDiss)), (slipDiss))

        if v[].yawControl.soilResponseCode == 0'u8:
          let lost = advanceFixedCells(st[].ring, belt, h, v[].soil, st[].shoePressure,
                                       v[].yawControl.scratch[side])
          if belt != T(0):
            addCompensatedTrackEnergy(v[].ledger.exitDissipation, v[].yawControl.ledgerCorrection[1], lost)
          st[].ring.phase = T(0)
          st[].ring.transitions = 0
        else:
          # Entry velocity at the leading edge of the patch.
          let entryLocal = if belt >= T(0): T(0.5) * st[].ring.length else: -T(0.5) * st[].ring.length
          let entryPoint = st[].center + st[].axisX * entryLocal
          let entryWheel = nearestTrackedWheel(st[], entryPoint)
          let entry = w.trackedSlipAt(st[], entryWheel, entryPoint, pos, postV, postA, belt)

          # Energy carried out by leaving shoes.
          var exitEnergy = 0.0
          block countExits:
            if belt != T(0):
              let halfPitch = T(0.5) * st[].ring.pitch
              var q = st[].ring.beltOffset() + belt * h
              var count = 0
              if belt > T(0):
                while q >= halfPitch and count < st[].ring.n:
                  let k = st[].ring.n - 1 - count
                  let j = sqrt(st[].ring.jx[k]*st[].ring.jx[k] + st[].ring.jy[k]*st[].ring.jy[k])
                  exitEnergy += float64(area * trackedElasticShearEnergy(v[].soil, st[].shoePressure[k], j))
                  q -= st[].ring.pitch
                  inc count
              else:
                while q < -halfPitch and count < st[].ring.n:
                  let k = count
                  let j = sqrt(st[].ring.jx[k]*st[].ring.jx[k] + st[].ring.jy[k]*st[].ring.jy[k])
                  exitEnergy += float64(area * trackedElasticShearEnergy(v[].soil, st[].shoePressure[k], j))
                  q += st[].ring.pitch
                  inc count

          var beforeAdv = 0.0
          if exitEnergy != 0.0 or abs(belt) > T(0):
            for k in 0 ..< st[].ring.n:
              let j = sqrt(st[].ring.jx[k]*st[].ring.jx[k] + st[].ring.jy[k]*st[].ring.jy[k])
              beforeAdv += float64(area * trackedElasticShearEnergy(v[].soil, st[].shoePressure[k], j))
          st[].ring.advanceBelt(belt, h, entry.ux, entry.uy)
          if st[].ring.transitions > 0:
            let entered = min(st[].ring.transitions, st[].ring.n)
            for e in 0 ..< entered:
              let idx = if belt >= T(0): e else: st[].ring.n - 1 - e
              let corrected = plasticShearStep(T(0), T(0), st[].ring.jx[idx], st[].ring.jy[idx],
                                               T(1), v[].soil.kShear)
              st[].ring.jx[idx] = corrected.x
              st[].ring.jy[idx] = corrected.y
            var afterAdv = 0.0
            for k in 0 ..< st[].ring.n:
              let j = sqrt(st[].ring.jx[k]*st[].ring.jx[k] + st[].ring.jy[k]*st[].ring.jy[k])
              afterAdv += float64(area * trackedElasticShearEnergy(v[].soil, st[].shoePressure[k], j))
            bookTrackedWork(v[], exitDissipation, 1, (T(exitEnergy)), (exitEnergy))
            # Remaining change: energy of entering shoes and pressure differences as shoes move.
            bookTrackedWork(v[], pressureWork, 0, (T((afterAdv - beforeAdv) + exitEnergy)), ((afterAdv - beforeAdv) + exitEnergy))

        let centerWheel = nearestTrackedWheel(st[], st[].center)
        let vg = w.trackedGroundVelocity(st[].wheelGround[centerWheel], st[].center)
        let groundSpeed = dot(postV + cross(postA, st[].center - pos) - vg, st[].axisX)
        let denom = max(abs(belt), abs(groundSpeed))
        st[].slip = if denom > T(1e-6): (belt - groundSpeed) / denom else: T(0)
      else:
        if v[].yawControl.soilResponseCode == 0'u8:
          st[].ring.phase = T(0)
          st[].ring.transitions = 0
        else:
          let entryX = T(0)
          st[].ring.advanceBelt(belt, h, entryX, T(0))
        st[].slip = T(0)

    if correctDynamicGround:
      let deltaGround = correctedGroundShear - groundShear
      bookTrackedWork(v[], groundWork, 9, (T(deltaGround)), (deltaGround))

    updateTrackedLedgerTotals(v[], trackedKineticEnergy(w.arena, di))

  w.trackedSystem.time += h
