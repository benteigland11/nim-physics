## Slice 82 VDRG snapshot chunk: optional vehicle aerodynamic drag.
## VEHI and DRVT are unchanged; this chunk is written only when drag is configured or recorded.
type
  VehicleAeroSnapshot[T: SomeFloat] = object
    cdA, airDensity: T
    ledger: VehicleAeroLedger[T]

func putVehicleAero[T: SomeFloat](w: var cgCodec.BinWriter; v: Vehicle[T]) =
  dvPut(w, v.aeroCdA)
  dvPut(w, v.aeroAirDensity)
  dvPut(w, v.aeroLedger.heat)
  dvPut(w, v.aeroLedger.lastHeat)
  dvPut(w, v.aeroLedger.force)
  dvPut(w, v.aeroLedger.residualMax)
  dvPut(w, v.aeroLedger.absResidualMax)
  dvPut(w, v.aeroLedger.lastAbsResidual)
  dvPut(w, v.aeroLedger.lastDeltaKE)
  dvPut(w, v.aeroLedger.vehicleResidualMax)
  dvPut(w, v.aeroLedger.vehicleResidualLast)

proc encodeVehicleAero[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagVdrg)
  w.putU32(1'u32)
  var n = 0
  for vi in 0 ..< wld.vehicleSystem.vehicles.len:
    if vehicleAeroRecorded(wld.vehicleSystem.vehicles[vi]): inc n
  w.putU32(uint32(n))
  for vi in 0 ..< wld.vehicleSystem.vehicles.len:
    if vehicleAeroRecorded(wld.vehicleSystem.vehicles[vi]):
      w.putU32(uint32(vi))
      putVehicleAero(w, wld.vehicleSystem.vehicles[vi])
  w.endChunk(tok)

proc decodeVehicleAero[T: SomeFloat](d: openArray[byte]; sp: ChunkSpan; st: var SnapshotStage[T];
                                    limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(sp)
  let version = rdU32(sr, d)
  if version != 1'u32:
    if not sr.ok(): return sr.err
    return seUnsupportedVersion
  if ssVehicle notin st.subsystems: return seInconsistentState
  let n = rdCount(sr, d, st.vehicle.vehicles.len, 4)
  if not sr.ok(): return sr.err
  if n == 0: return seInconsistentState
  var previous = -1
  for k in 0 ..< n:
    let idx = int(rdU32(sr, d))
    if not sr.ok(): return sr.err
    if idx <= previous or idx >= st.vehicle.vehicles.len: return seInconsistentState
    previous = idx
    var a: VehicleAeroSnapshot[T]
    dvGet(sr, d, a.cdA)
    dvGet(sr, d, a.airDensity)
    dvGet(sr, d, a.ledger.heat)
    dvGet(sr, d, a.ledger.lastHeat)
    dvGet(sr, d, a.ledger.force)
    dvGet(sr, d, a.ledger.residualMax)
    dvGet(sr, d, a.ledger.absResidualMax)
    dvGet(sr, d, a.ledger.lastAbsResidual)
    dvGet(sr, d, a.ledger.lastDeltaKE)
    dvGet(sr, d, a.ledger.vehicleResidualMax)
    dvGet(sr, d, a.ledger.vehicleResidualLast)
    if not sr.ok(): return sr.err
    if a.cdA < T(0) or a.airDensity < T(0) or a.ledger.residualMax < T(0) or
       a.ledger.absResidualMax < 0.0 or a.ledger.lastAbsResidual < 0.0 or
       a.ledger.vehicleResidualMax < T(0) or a.ledger.vehicleResidualLast < 0.0:
      return seInconsistentState
    st.vehicle.vehicles[idx].aeroCdA = a.cdA
    st.vehicle.vehicles[idx].aeroAirDensity = a.airDensity
    st.vehicle.vehicles[idx].aeroLedger = a.ledger
    if not vehicleAeroRecorded(st.vehicle.vehicles[idx]): return seInconsistentState
  sr.finishSpan()
