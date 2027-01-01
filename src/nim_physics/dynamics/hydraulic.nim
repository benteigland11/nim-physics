## Public types, validation and storage for hydraulic cylinders driven by 4/3
## proportional valves (Slice 86). World procedures are in world_hydraulic.nim.
##
## Model: chamber continuity dp/dt = beta/V (q_valve - s*A*v), regularized orifice flows,
## theta-method soft row (pressures recovered at vbar = theta*v+ + (1-theta)*v, Note 345),
## active-set cavitation floor and an exact discrete energy ledger (Note 346).

import std/math
import ../math/vec3
import ./arena
import cg/universal_fluid_power_nim/src/fluid_power_lib as fp
export fp.ActuatorRow, fp.ChamberFlows, fp.ChamberCoeff, fp.StepEnergy

type
  HydraulicHandle* = object
    index*, gen*: uint32

  HydraulicError* = object of ValueError

  HydraulicCylinderDef*[T: SomeFloat] = object
    bodyA*: BodyHandle          ## barrel body; InvalidBodyHandle = world (anchorA in world frame)
    bodyB*: BodyHandle          ## rod body
    anchorA*, anchorB*: Vec3[T] ## body-local mount points; the axis runs from A to B
    boreArea*: T                ## cap-side piston area (m^2)
    rodSideArea*: T             ## annulus area (m^2), <= boreArea; equal for a symmetric through-rod cylinder
    closedLength*: T            ## mount-to-mount length at zero extension (m)
    stroke*: T                  ## usable stroke (m)
    deadVolumeA*, deadVolumeB*: T ## hose + dead volume per chamber (m^3)
    bulkModulus*: T             ## effective bulk modulus (Pa)
    viscousFriction*: T         ## seal viscous coefficient (N s/m)
    theta*: T                   ## theta-method weight in [0.5, 1]; default 0.6 (Note 346)
    initialPressureA*, initialPressureB*: T ## Pa; both 0 = tank pressure

  ValveDef*[T: SomeFloat] = object
    maxArea*: T                 ## fully open metering area per edge (m^2)
    overlap*: T                 ## spool overlap (deadband) as a command fraction
    leakArea*: T                ## closed-centre leakage area per edge (m^2)
    dischargeCoeff*: T          ## Cd, typically 0.6-0.7
    transitionPressure*: T      ## orifice regularization pressure (Pa)
    openCenter*: bool           ## open-centre underlapped spool (Naya 2011): all four edges
                                ## are half open at u = 0 and vary linearly with u

  HydraulicSupply*[T: SomeFloat] = object
    supplyPressure*, tankPressure*: T
    fluidDensity*: T
    cavitationPressure*: T      ## chamber pressure floor (Pa, absolute model floor)
    reliefCrack*, reliefFull*: T ## port relief ramp; reliefArea = 0 disables
    reliefArea*: T

  HydraulicLedger*[T: SomeFloat] = object
    ## Cumulative energy (J). pumpWork - throttleLoss - mechanicalWork - compression - floorLoss
    ## = fluidStorage change, to round-off. mechanicalWork - sealLoss is the work the row
    ## delivered to the bodies (theta = 0.5 exact; theta > 0.5 adds numerical dissipation).
    pumpWork*, throttleLoss*, reliefFlowVolume*, fluidStorage*, compression*, floorLoss*: T
    mechanicalWork*, sealLoss*: T
    endStopWork*: T             ## energy absorbed by the stroke end stops (subset of mechanical/kinetic energy)
    numericalLoss*: T           ## energy lost by the theta integration and the actuator impulse
    numericalGain*: T           ## energy added by cavitation clamping or other impulse mismatch

  HydraulicState*[T: SomeFloat] = object
    pressureA*, pressureB*: T
    extension*, extensionRate*: T
    force*: T                   ## mean axial force over the last substep (N, + extends)
    command*: T
    cavitatingA*, cavitatingB*: bool
    endStop*: int32
    endStopEvents*: uint32

  HydraulicRecord*[T: SomeFloat] = object
    alive*: bool
    gen*: uint32
    def*: HydraulicCylinderDef[T]
    valve*: ValveDef[T]
    supply*: HydraulicSupply[T]
    command*: T
    pA*, pB*: T
    prepared*: bool
    ia*, ib*: int32             ## dense indices (-1 world)
    n*, rA*, rB*: Vec3[T]
    wA*, wB*: Vec3[T]           ## I^-1 (r x n)
    kInv*: T
    vOld*: T
    x*: T
    volA*, volB*: T
    row*: ActuatorRow[T]
    flows*: ChamberFlows[T]
    impulse*: T
    island*: int32
    cavA*, cavB*: bool
    reliefQA*, reliefGA*, reliefQB*, reliefGB*: T ## linearized relief outflow
    rate*, force*: T
    limitImpulse*: T            ## accumulated end-stop impulse this substep (+ extends)
    endStop*: int32             ## -1 retracted stop, +1 extended stop, 0 free (last substep)
    endStopEvents*: uint32      ## number of end-stop engagements
    ledger*: HydraulicLedger[T]
    plantedFault*: uint8        ## negative controls only: 1 = mode-2 pressure recovery, 2 = 1% unbooked inflow

  HydraulicSystem*[T: SomeFloat] = object
    slots*: seq[HydraulicRecord[T]]
    free*: seq[uint32]
    liveCount*: int
    islandLists*: seq[seq[int32]]   ## island-parallel partition (rebuilt each step)
    nonDynamic*: seq[int32]

func defaultValve*[T: SomeFloat](maxArea: T): ValveDef[T] =
  ValveDef[T](maxArea: maxArea, overlap: T(0), leakArea: T(0), dischargeCoeff: T(0.67), transitionPressure: T(1e4))

func defaultSupply*[T: SomeFloat](supplyPressure: T): HydraulicSupply[T] =
  HydraulicSupply[T](supplyPressure: supplyPressure, tankPressure: T(0.2e6), fluidDensity: T(850),
    cavitationPressure: T(0), reliefCrack: T(0), reliefFull: T(0), reliefArea: T(0))

func hyFinite[T](x: T): bool {.inline.} = classify(x) notin {fcNan, fcInf}

proc validateHydraulic*[T: SomeFloat](d: HydraulicCylinderDef[T]; v: ValveDef[T]; s: HydraulicSupply[T]) =
  template req(cond: bool; msg: string) =
    if not cond: raise newException(HydraulicError, msg)
  for x in [d.anchorA.x, d.anchorA.y, d.anchorA.z, d.anchorB.x, d.anchorB.y, d.anchorB.z,
            d.boreArea, d.rodSideArea, d.closedLength, d.stroke, d.deadVolumeA, d.deadVolumeB,
            d.bulkModulus, d.viscousFriction, d.theta, d.initialPressureA, d.initialPressureB,
            v.maxArea, v.overlap, v.leakArea, v.dischargeCoeff, v.transitionPressure,
            s.supplyPressure, s.tankPressure, s.fluidDensity, s.cavitationPressure,
            s.reliefCrack, s.reliefFull, s.reliefArea]:
    req(hyFinite(x), "hydraulic parameters must be finite")
  req(d.boreArea > T(0), "boreArea must be > 0")
  req(d.rodSideArea > T(0) and d.rodSideArea <= d.boreArea, "rodSideArea must be in (0, boreArea]")
  req(d.closedLength > T(0) and d.stroke > T(0), "closedLength and stroke must be > 0")
  req(d.deadVolumeA > T(0) and d.deadVolumeB > T(0), "dead volumes must be > 0")
  req(d.bulkModulus > T(0), "bulkModulus must be > 0")
  req(d.viscousFriction >= T(0), "viscousFriction must be >= 0")
  req(d.theta >= T(0.5) and d.theta <= T(1), "theta must be in [0.5, 1]")
  req(d.initialPressureA >= T(0) and d.initialPressureB >= T(0), "initial pressures must be >= 0")
  req(v.maxArea >= T(0) and v.leakArea >= T(0), "valve areas must be >= 0")
  req(v.overlap >= T(0) and v.overlap < T(1), "overlap must be in [0, 1)")
  req(v.dischargeCoeff > T(0) and v.transitionPressure > T(0), "Cd and transitionPressure must be > 0")
  req(s.fluidDensity > T(0), "fluidDensity must be > 0")
  req(s.supplyPressure > s.tankPressure and s.tankPressure >= s.cavitationPressure, "need supply > tank >= floor")
  req(s.reliefArea >= T(0), "reliefArea must be >= 0")
  if s.reliefArea > T(0):
    req(s.reliefFull > s.reliefCrack and s.reliefCrack > s.tankPressure, "relief needs tank < crack < full")
