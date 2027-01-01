## Build Slice 84: skid-steer tracked vehicles. Types and energy accounting.
## Imports the Cartograph widget universal-track-terramechanics-nim; soils come from the tire widget.
import std/math
import cg/universal_track_terramechanics_nim/src/track_terramechanics_lib as trackLib
import cg/universal_vehicle_tire3d_nim/src/vehicle_tire3d_lib as tireLib
import ../math/[vec3, quat]
import ./arena
import ../determinism

export trackLib.ShoeRing, trackLib.HighPass, trackLib.ShoeLaw
export trackLib.initShoeRing, trackLib.shoeXFromFront, trackLib.accumulateSlip
export trackLib.advanceBelt, trackLib.shoeStress, trackLib.shoeShearEnergy
export trackLib.trapezoidPressure, trackLib.janosiHanamotoTraction
export trackLib.bekkerTrackSinkage, trackLib.bekkerTrackCompaction
export trackLib.highPassGuardZeta, trackLib.firmShoeLaw, trackLib.shoeLawFromSoil
export trackLib.shoeTangentStiffness, trackLib.initHighPass, trackLib.updateHighPass
export trackLib.tauLimit, trackLib.beltOffset
export trackLib.YawDamper, trackLib.FixedCellScratch
export trackLib.initFixedCellScratch, trackLib.bristleToNormalized, trackLib.normalizedToBristle
export trackLib.mcSlope, trackLib.advanceFixedCells, trackLib.modalYawDamping
export trackLib.updateYawFilter, trackLib.solveYawSystem, trackLib.addCompensatedTrackEnergy

type
  TrackSoilResponse* = enum
    tsrContinuousYaw = 0       ## New default
    tsrLegacyDiscrete = 1      ## Slice 84-86 behavior

  TrackedYawControl*[T: SomeFloat] = object
    soilResponseCode*: uint8   ## 0 continuous, 1 legacy
    yawDamperZeta*: T
    yawDampingConfigured*: bool
    hasAdvanced*: bool
    filters*: array[2, YawDamper[T]]
    ledgerCorrection*: array[11, float64]
    scratch*: array[2, FixedCellScratch[T]]
    cellTau*: array[2, seq[Vec3[T]]]  ## Scratch (x = tx, y = ty): midpoint cell stress used for force and ledger (Note 353)
    subcellCouple*: array[2, T]       ## Scratch: summed sub-cell lateral-stress couple force [N] (Note 355)
    groundBodies*: seq[BodyHandle]
    groundForce*: array[3, seq[Vec3[T]]]
    groundTorque*: array[3, seq[Vec3[T]]]

  TrackConfig*[T: SomeFloat] = object
    side*: int8                     ## +1 left, -1 right
    roadWheels*: seq[Vec3[T]]       ## Hardpoints in chassis frame, front to back
    suspDirLocal*: Vec3[T]
    restLength*, springK*, bumpDamp*, reboundDamp*, wheelRadius*: T
    patchLength*, width*, pitch*: T
    sprocketRadius*, beltInertia*: T
    maxTorque*, maxPower*, maxBrakeTorque*, servoGain*: T
    damperZeta*, damperTauF*: T

  TrackState*[T: SomeFloat] = object
    ring*: ShoeRing[T]
    hp*: HighPass[T]
    omega*, angle*: T
    wheelComp*, wheelCompVel*, wheelLoad*: seq[T]
    wheelContact*: seq[bool]
    normalLoad*, pitchMoment*, sinkage*, compactionForce*: T
    fx*, fy*, mz*: T
    mzLateral*: T                   ## Lateral-shear moment about the track contact centre (report only)
    motorTorque*, brakeTorque*, slip*: T
    center*, normal*, axisX*, axisY*: Vec3[T]
    dampX*, dampY*, resistX*, resistY*: T
    wheelGround*: seq[BodyHandle]
    wheelPoint*, wheelNormal*: seq[Vec3[T]]
    shoePressure*: seq[T]
    reactionF*, reactionT*: seq[Vec3[T]]
    yawDamperTorque*: T             ## Report only

  TrackedControls*[T: SomeFloat] = object
    speedLeft*, speedRight*: T      ## Commanded belt speeds [m/s]
    brakeLeft*, brakeRight*: T      ## [0, 1]
    freeLeft*, freeRight*: bool     ## Disengage hydrostatic drive (towing or coasting)

  TrackedLedger*[T: SomeFloat] = object
    motorWork*, brakeWork*, externalGravityWork*: T
    suspensionWork*, contactWork*, pressureWork*: T
    deltaKEChassis*, deltaKEBelt*, deltaUShear*: T
    exitDissipation*, slipDissipation*, damperDissipation*, compactionWork*: T
    groundWork*: T
    residual*, transferred*: T
    initialKE*, lastKE*, lastShear*: float64
    initialShear*, initialBeltKE*: float64
    initialized*: bool

  TrackedVehicle*[T: SomeFloat] = object
    chassis*: BodyHandle
    tracks*: array[2, TrackConfig[T]]
    states*: array[2, TrackState[T]]
    controls*: TrackedControls[T]
    soil*: ShoeLaw[T]
    soilParams*: tireLib.SoilParams[T]
    firm*: bool
    ledger*: TrackedLedger[T]
    plantedLeak*: bool              ## Test fault: 1 % extra shear force on the chassis, not booked
    plantedLateralScale*: T         ## Test fault: scale lateral shoe stress by (1 + this); 0 = off
    yawControl*: TrackedYawControl[T]

  TrackedSystem*[T: SomeFloat] = object
    vehicles*: seq[TrackedVehicle[T]]
    time*: T

  TrackReport*[T: SomeFloat] = object
    beltSpeed*, groundSpeed*, slip*, normalLoad*, pitchMoment*: T
    sinkage*, compactionForce*, fx*, fy*, motorTorque*, brakeTorque*: T
    mz*: T         ## Ground yaw moment of shoe shear + damper about the chassis centre; ~0 in any steady turn
    mzLateral*: T  ## Turning resistance: lateral-shear moment about this track's own contact centre
    contacts*: int
    yawDamperTorque*: T  ## Report only

  TrackedReport*[T: SomeFloat] = object
    position*, linearVelocity*, angularVelocity*: Vec3[T]
    speed*, yawRate*, pitch*, yaw*: T
    tracks*: array[2, TrackReport[T]]
    ledger*: TrackedLedger[T]

func isActive*[T: SomeFloat](sys: TrackedSystem[T]): bool {.inline.} =
  sys.vehicles.len > 0

func suspensionSpringDamper*[T: SomeFloat](comp, compVel, springK, bumpDamp, reboundDamp: T): T {.inline.} =
  ## Asymmetric spring/damper law shared by wheeled and tracked vehicles.
  let dampC = if compVel >= T(0.0): bumpDamp else: reboundDamp
  springK * comp + dampC * compVel

func plasticShearStep*[T: SomeFloat](oldX, oldY, ux, uy, h, K: T): tuple[x, y: T] =
  ## Exact constant-slip update of the elastoplastic bristle state
  ## dz/dt = u/K - |u|/K z. The returned displacement is the equivalent
  ## Janosi-Hanamoto displacement, so shoeStress applies unchanged.
  ## Range (Note 340): free-pivot turning moment within 1 % of Wong-Chiang (stress opposite
  ## the sliding velocity) for K/L <= 0.01; the bristle forgets direction over ~K, so it
  ## drifts to about -8 % at K/L 0.037 (OQ-S85-2).
  let speed = sqrt(ux * ux + uy * uy)
  if speed <= T(0) or h <= T(0) or K <= T(0):
    return (x: oldX, y: oldY)
  let jm = sqrt(oldX * oldX + oldY * oldY)
  var zx, zy: T
  if jm > T(0):
    let f = (T(1) - exp(-jm / K)) / jm
    zx = oldX * f
    zy = oldY * f
  let decay = exp(-speed * h / K)
  let grow = T(1) - decay
  zx = zx * decay + (ux / speed) * grow
  zy = zy * decay + (uy / speed) * grow
  let zm = sqrt(zx * zx + zy * zy)
  if zm <= T(0):
    return (x: T(0), y: T(0))
  let limit = when T is float32: T(0.99999) else: T(0.999999999)
  let zc = min(zm, limit)
  let j = -K * ln(T(1) - zc)
  (x: zx / zm * j, y: zy / zm * j)

func trackedElasticShearEnergy*[T: SomeFloat](law: ShoeLaw[T]; p, j: T): T {.inline.} =
  ## Recoverable elastic energy of the bounded bristle; the remainder of shear work is heat.
  if p <= T(0) or j <= T(0) or law.kShear <= T(0): return T(0)
  let z = T(1) - exp(-abs(j) / law.kShear)
  T(0.5) * tauLimit(law, p) * law.kShear * z * z

func trackedShearEnergy*[T: SomeFloat](v: TrackedVehicle[T]): float64 =
  for side in 0 .. 1:
    let st = unsafeAddr v.states[side]
    let area = st[].ring.width * st[].ring.pitch
    for k in 0 ..< st[].ring.n:
      let j = sqrt(st[].ring.jx[k] * st[].ring.jx[k] + st[].ring.jy[k] * st[].ring.jy[k])
      result += float64(area * trackedElasticShearEnergy(v.soil, st[].shoePressure[k], j))

func trackedLedgerResidual*[T: SomeFloat](l: TrackedLedger[T]): T =
  l.motorWork + l.brakeWork + l.externalGravityWork + l.suspensionWork + l.contactWork + l.pressureWork -
    (l.deltaKEChassis + l.deltaKEBelt + l.deltaUShear + l.exitDissipation + l.slipDissipation +
     l.damperDissipation + l.compactionWork + l.groundWork)

func trackedLedgerEnergyFlow*[T: SomeFloat](l: TrackedLedger[T]): T =
  abs(l.motorWork) + abs(l.brakeWork) + abs(l.externalGravityWork) + abs(l.suspensionWork) +
  abs(l.contactWork) + abs(l.pressureWork) + abs(l.deltaKEChassis) + abs(l.deltaKEBelt) +
  abs(l.deltaUShear) + abs(l.exitDissipation) + abs(l.slipDissipation) +
  abs(l.damperDissipation) + abs(l.compactionWork) + abs(l.groundWork)

func trackedLedgerRelative*[T: SomeFloat](l: TrackedLedger[T]): float64 =
  let r = abs(float64(trackedLedgerResidual(l)))
  let f = float64(trackedLedgerEnergyFlow(l))
  if f > 0: r / f
  elif r == 0: 0.0
  else: Inf

func trackedKineticEnergyOf*[T: SomeFloat](a: BodyArena[T]; idx: int; v, ang: Vec3[T]): float64 =
  let st = unsafeAddr a.states[idx]
  let sim = unsafeAddr a.sims[idx]
  if st[].invMass <= T(0): return 0
  result = 0.5 * (float64(v.x)*float64(v.x) + float64(v.y)*float64(v.y) + float64(v.z)*float64(v.z)) / float64(st[].invMass)
  let rot = if lengthSq(st[].deltaRotVec) > T(0):
      normalize(quatFromRotationVector(st[].deltaRotVec) * sim[].rot)
    else: sim[].rot
  let wb = rotate(conj(rot), ang)
  let ii = sim[].invInertiaBody
  if ii.x > T(0): result += 0.5 * float64(wb.x) * float64(wb.x) / float64(ii.x)
  if ii.y > T(0): result += 0.5 * float64(wb.y) * float64(wb.y) / float64(ii.y)
  if ii.z > T(0): result += 0.5 * float64(wb.z) * float64(wb.z) / float64(ii.z)

func trackedKineticEnergy*[T: SomeFloat](a: BodyArena[T]; idx: int): float64 =
  trackedKineticEnergyOf(a, idx, a.states[idx].linVel, a.states[idx].angVel)

func hashTrackedValue[A](h: var StateHasher; value: A) =
  when A is SomeFloat:
    h.update(value)
  elif A is bool:
    h.updateUint64(if value: 1'u64 else: 0'u64)
  elif A is SomeInteger or A is enum:
    h.updateUint64(uint64(int64(ord(value))))
  elif A is array or A is seq:
    h.updateUint64(uint64(value.len))
    for i in 0 ..< value.len:
      h.hashTrackedValue(value[i])
  elif A is object:
    for name, field in value.fieldPairs:
      # Slice 85 report-only / test-fault fields stay out of the state hash (and TRKV).
      when name != "mzLateral" and name != "plantedLateralScale" and name != "yawControl" and name != "yawDamperTorque":
        h.hashTrackedValue(field)
  else:
    {.error: "unsupported tracked hash field".}

func trackedYawFlags*[T: SomeFloat](c: TrackedYawControl[T]): uint8 {.inline.} =
  (if c.yawDampingConfigured: 1'u8 else: 0'u8) or (if c.hasAdvanced: 2'u8 else: 0'u8)

func hashTrackedSystem*[T: SomeFloat](h: var StateHasher; sys: TrackedSystem[T]) =
  h.updateUint64(0x54524B56'u64)
  h.hashTrackedValue(sys)
  for vi in 0 ..< sys.vehicles.len:
    let c = unsafeAddr sys.vehicles[vi].yawControl
    if c[].soilResponseCode == 0'u8:
      h.updateUint64(0x53383759'u64)
      h.updateUint64(uint64(vi))
      h.hashTrackedValue(c[].soilResponseCode)
      h.hashTrackedValue(trackedYawFlags(c[]))
      h.hashTrackedValue(c[].yawDamperZeta)
      h.hashTrackedValue(c[].filters[0].lateral)
      h.hashTrackedValue(c[].filters[0].longitudinal)
      h.hashTrackedValue(c[].filters[1].lateral)
      for i in 0 ..< 11:
        h.hashTrackedValue(c[].ledgerCorrection[i])

proc allocateTrackedYawBuffers*[T: SomeFloat](v: var TrackedVehicle[T]) =
  ## Allocate per-track scratch and aggregate ground buffers for either mode.
  var wheels = 0
  for side in 0 .. 1:
    v.yawControl.scratch[side] = initFixedCellScratch(v.states[side].ring)
    v.yawControl.cellTau[side] = newSeq[Vec3[T]](v.states[side].ring.n)
    wheels += v.tracks[side].roadWheels.len
  v.yawControl.groundBodies = newSeq[BodyHandle](wheels)
  for m in 0 .. 2:
    v.yawControl.groundForce[m] = newSeq[Vec3[T]](wheels)
    v.yawControl.groundTorque[m] = newSeq[Vec3[T]](wheels)

