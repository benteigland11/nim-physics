## Flight subsystem state, explicit energy ledger and canonical hashing.
import std/math
import ../math/[vec3, mat3, quat]
import ../determinism
import ../numerical_validation
import ../dynamics/arena
import ./controller
import ./trim
from cg/universal_drivetrain_nim/src/drivetrain_lib import ledgerRelativeResidual

export controller, trim

type
  AircraftId* = object
    body*: BodyHandle
    slot*, generation*: uint32

  FlightEnvironment*[T: SomeFloat] = object
    atmosphere*: AtmosphereConfig[T]
    wind*: Vec3[T]                   ## constant, world frame
    boundary*: BoundaryPolicy

  FlightWork* = enum fwThrust, fwAero, fwAeroMoment, fwEngineMoment
  DiscreteWork* = enum
    dwThrust, dwAero, dwAeroMoment, dwEngineMoment,
    dwGravity, dwPotential, dwExternal, dwBaseRemainder,
    dwOther, dwExternalEdit

  FlightEnergyLedger* = object
    initialEnergyJ*: float64
    physical*: array[FlightWork, float64]
    discrete*: array[DiscreteWork, float64]
    physicalAbsJ*, discreteAbsJ*: float64

  FlightClosure* = object
    deltaEnergyJ*: float64
    discreteResidualJ*, physicalResidualJ*: float64
    discreteRelative*, physicalRelative*: float64

  FlightCheckpoint*[T: SomeFloat] = object
    pos*, linVel*, angVel*: Vec3[T]
    rot*: Quat[T]

  AircraftRecord*[T: SomeFloat] = object
    active*: bool
    generation*: uint32
    body*: BodyHandle
    principalRot*: Quat[T]           ## q_AP
    principalInertia*: Vec3[T]
    installedInvMass*: T
    installedInvInertia*: Vec3[T]
    power*: T
    surfaces*, direct*: FlightCommand[T]
    mode*: FlightControlMode
    loadMode*: FlightLoadMode
    autopilot*: AutopilotCommand[T]
    controller*: ControllerState[T]
    schedule*: FlightSchedule[T]
    scheduleCursor*: int
    flags*, stickyFlags*, commandFlags*: FlightFlags
    wrench*: FlightWrench[T]
    ledger*: FlightEnergyLedger
    checkpoint*: FlightCheckpoint[T] ## last closed state, including external-edit detection

  FlightScratch*[T: SomeFloat] = object
    start*, entry*, afterFlight*: FlightCheckpoint[T]
    started*: bool
    controllerFlags*: FlightFlags

  FlightKernel* = enum fkSerial, fkTeam
  FlightSystem*[T: SomeFloat] = object
    env*: FlightEnvironment[T]
    timeS*: float64
    substeps*: uint64
    liveCount*: int
    slots*: seq[AircraftRecord[T]]
    sets*: seq[AircraftSet[T]]       ## parallel to slots; copied at creation
    digests*: seq[uint64]            ## parallel to slots
    fault*: NumericalDiagnostic
    kernelSubsteps*: array[FlightKernel, uint64] ## diagnostic only
    scratch*: seq[FlightScratch[T]] ## internal, transient within a frame
    inFrame*: bool
    islandRuns*: uint64 ## diagnostic only; excluded from hashing



func flightActive*[T: SomeFloat](f: FlightSystem[T]): bool {.inline.} = f.liveCount > 0

func flightUsed*[T: SomeFloat](f: FlightSystem[T]): bool {.inline.} =
  f.slots.len > 0 or f.env != default(FlightEnvironment[T])

func hashFlightValue*[X](hs: var StateHasher; x: X) =
  when X is SomeFloat:
    hs.update(x)
  elif X is bool or X is enum:
    hs.updateUint64(uint64(ord(x)))
  elif X is SomeInteger:
    when X is uint64 or X is uint32 or X is uint16 or X is uint8:
      hs.updateUint64(uint64(x))
    else:
      hs.updateUint64(cast[uint64](int64(x)))
  elif X is char:
    hs.updateUint64(uint64(ord(x)))
  elif X is string:
    hs.updateUint64(uint64(x.len))
    for ch in x:
      hs.updateUint64(uint64(ord(ch)))
  elif X is set:
    var bits = 0'u64
    for e in x:
      bits = bits or (1'u64 shl ord(e))
    hs.updateUint64(bits)
  elif X is seq:
    hs.updateUint64(uint64(x.len))
    for i in 0 ..< x.len:
      hashFlightValue(hs, x[i])
  elif X is array:
    hs.updateUint64(uint64(x.len))
    for v in items(x):
      hashFlightValue(hs, v)
  elif X is object or X is tuple:
    for name, value in fieldPairs(x):
      hashFlightValue(hs, value)
  else:
    {.error: "unsupported type in flight hash".}

func aircraftDigest*[T: SomeFloat](s: AircraftSet[T]): uint64 =
  var hs = initStateHasher()
  for name, value in fieldPairs(s):
    when name != "provenance":
      hashFlightValue(hs, value)
  hs.finish()

func hashFlightSystem*[T: SomeFloat](hs: var StateHasher; f: FlightSystem[T]) =
  if not f.flightUsed: return
  hs.updateUint64(0x464C4754'u64)
  hashFlightValue(hs, f.env)
  hs.update(f.timeS)
  hashFlightValue(hs, f.substeps)
  hs.updateUint64(uint64(f.slots.len))
  for k in 0 ..< f.slots.len:
    template a: untyped = f.slots[k]
    hashFlightValue(hs, a.active)
    hashFlightValue(hs, a.generation)
    if a.active:
      hashFlightValue(hs, a.body.index)
      hashFlightValue(hs, a.body.gen)
      hashFlightValue(hs, f.digests[k])
      hashFlightValue(hs, a.principalRot)
      hashFlightValue(hs, a.principalInertia)
      hashFlightValue(hs, a.installedInvMass)
      hashFlightValue(hs, a.installedInvInertia)
      hashFlightValue(hs, a.power)
      hashFlightValue(hs, a.surfaces)
      hashFlightValue(hs, a.direct)
      hashFlightValue(hs, a.mode)
      hashFlightValue(hs, a.loadMode)
      hashFlightValue(hs, a.autopilot)
      hashFlightValue(hs, a.controller)
      hashFlightValue(hs, a.schedule)
      hashFlightValue(hs, a.scheduleCursor)
      hashFlightValue(hs, a.flags)
      hashFlightValue(hs, a.stickyFlags)
      hashFlightValue(hs, a.commandFlags)
      hashFlightValue(hs, a.wrench)
      hashFlightValue(hs, a.ledger)
      hashFlightValue(hs, a.checkpoint)


func flightVec64*[T: SomeFloat](v: Vec3[T]): Vec3[float64] {.inline.} =
  vec3(float64(v.x), float64(v.y), float64(v.z))


func principalAngularRate*[T: SomeFloat](c: FlightCheckpoint[T]; worldAngular: Vec3[T]): Vec3[float64] =
  ## Angular components in the principal frame, computed in float64.
  let x = -float64(c.rot.x)
  let y = -float64(c.rot.y)
  let z = -float64(c.rot.z)
  let w = float64(c.rot.w)
  let v = flightVec64(worldAngular)
  let u = vec3(x, y, z)
  let t = cross(u, v) * 2.0
  v + t * w + cross(u, t)

func sameFlightCheckpoint*[T: SomeFloat](a, b: FlightCheckpoint[T]): bool {.inline.} =
  a.pos == b.pos and a.linVel == b.linVel and a.angVel == b.angVel and a.rot == b.rot

func finiteCheckpoint*[T: SomeFloat](c: FlightCheckpoint[T]): bool {.inline.} =
  finiteVec(c.pos) and finiteVec(c.linVel) and finiteVec(c.angVel) and
    allFinite4(c.rot.x, c.rot.y, c.rot.z, c.rot.w)

func weightedDelta(a, b, weight: Vec3[float64]): float64 {.inline.} =
  0.5 * (weight.x * (a.x - b.x) * (a.x + b.x) +
         weight.y * (a.y - b.y) * (a.y + b.y) +
         weight.z * (a.z - b.z) * (a.z + b.z))

func linearKineticDelta*(m: float64; before, after: Vec3[float64]): float64 {.inline.} =
  weightedDelta(after, before, vec3(m, m, m))

func angularKineticDelta*(principal, before, after: Vec3[float64]): float64 {.inline.} =
  weightedDelta(after, before, principal)

func flightKineticDelta*[T: SomeFloat](a: AircraftRecord[T]; m: float64;
    before, after: FlightCheckpoint[T]): float64 =
  if before.linVel == after.linVel and before.angVel == after.angVel and before.rot == after.rot:
    return 0.0
  let dl = linearKineticDelta(m, flightVec64(before.linVel), flightVec64(after.linVel))
  let wb = principalAngularRate(before, before.angVel)
  let wa = principalAngularRate(after, after.angVel)
  dl + angularKineticDelta(flightVec64(a.principalInertia), wb, wa)

func flightPotentialDelta*[T: SomeFloat](m: float64; g: Vec3[T];
    before, after: Vec3[T]): float64 {.inline.} =
  -m * dot(flightVec64(g), flightVec64(after) - flightVec64(before))

func flightEnergy*[T: SomeFloat](a: AircraftRecord[T]; m: float64; g: Vec3[T];
    c: FlightCheckpoint[T]): float64 =
  let v = flightVec64(c.linVel)
  let w = principalAngularRate(c, c.angVel)
  let p = flightVec64(a.principalInertia)
  0.5 * m * dot(v, v) + 0.5 * (p.x * w.x * w.x + p.y * w.y * w.y + p.z * w.z * w.z) -
    m * dot(flightVec64(g), flightVec64(c.pos))

func addDiscrete*(l: var FlightEnergyLedger; ch: DiscreteWork; value: float64) {.inline.} =
  l.discrete[ch] += value
  l.discreteAbsJ += abs(value)
  if ch in {dwOther, dwExternal, dwExternalEdit}:
    l.physicalAbsJ += abs(value)

func addPhysical*(l: var FlightEnergyLedger; ch: FlightWork; value: float64) {.inline.} =
  l.physical[ch] += value
  l.physicalAbsJ += abs(value)

func closure*(l: FlightEnergyLedger; currentEnergy: float64): FlightClosure =
  result.deltaEnergyJ = currentEnergy - l.initialEnergyJ
  var ds, ps = 0.0
  for ch in DiscreteWork: ds += l.discrete[ch]
  for ch in FlightWork: ps += l.physical[ch]
  result.discreteResidualJ = result.deltaEnergyJ - ds
  result.physicalResidualJ = result.deltaEnergyJ - ps - l.discrete[dwOther] -
    l.discrete[dwExternal] - l.discrete[dwExternalEdit]
  result.discreteRelative = ledgerRelativeResidual(result.discreteResidualJ, l.discreteAbsJ)
  result.physicalRelative = ledgerRelativeResidual(result.physicalResidualJ, l.physicalAbsJ)

func finiteFlightData*[X](x: X): bool =
  when X is SomeFloat:
    isFiniteBits(x)
  elif X is string:
    true
  elif X is seq or X is array:
    for v in items(x):
      if not finiteFlightData(v): return false
    true
  elif X is object or X is tuple:
    for value in fields(x):
      if not finiteFlightData(value): return false
    true
  else:
    true
