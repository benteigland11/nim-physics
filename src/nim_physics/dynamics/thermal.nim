## Build Slice 78 (Notes 309-311): thermal rigid bodies — types.
## Each opted-in body carries one lumped temperature. Behaviour lives in world_thermal.nim
## (included by world.nim); the heat network solver is the Cartograph widget
## universal-thermal-network-nim.

import ../math/vec3
import ./arena
import cg/universal_thermal_network_nim/src/thermal_network_lib
export thermal_network_lib

type
  ThermalMaterial*[T: SomeFloat] = object
    heatCapacity*: T       ## c_p, J/(kg K), > 0
    conductivity*: T       ## k, W/(m K), > 0
    density*: T            ## kg/m^3; 0 = mass / shape volume
    emissivity*: T         ## 0..1 (radiation to ambient)
    convectionCoeff*: T    ## h, W/(m^2 K) (convection to ambient)
    youngsModulus*: T      ## Pa, for the Hertz contact spot radius
    poisson*: T
    flatContactRadius*: T  ## R* proxy (m) when both touching features are flat
    partitionWeight*: T    ## 0 = effusivity split of frictional heat; > 0 overrides the effusivity

  ThermalSlot*[T: SomeFloat] = object
    handle*: BodyHandle
    active*: bool
    material*: ThermalMaterial[T]
    temperature*: float64  ## K (thermal state is float64 for every T: per-step increments at room
                           ## temperature are below the float32 ulp of ~3e-5 K)
    pendingHeat*: float64  ## J queued by addHeat for the next step

  ThermalLedger* = object
    ## Cumulative joules since the system was created or restored.
    ## Identity: change of sum(C*T) over dynamic thermal bodies =
    ##   dissipationHeat + externalHeat - convectionLoss - radiationLoss - reservoirHeat.
    dissipationHeat*: float64    ## mechanical energy removed by contacts, booked as heat
    externalHeat*: float64       ## addHeat sources applied
    convectionLoss*: float64
    radiationLoss*: float64
    reservoirHeat*: float64      ## heat entering static/kinematic thermal bodies (fixed temperature)
    numericalGain*: float64      ## mechanical energy gained in contact components (never booked as cooling)
    unaccounted*: float64        ## signed mechanical energy change of components that cannot be attributed
    noImpulseEnergy*: float64  ## signed energy change of touching components whose contacts carried no
                               ## impulse (integrator drift with speculative contacts), not booked as heat
    ineligibleSteps*: int  ## component-steps whose energy went to unaccounted
    lastIterations*: int
    lastConverged*: bool
    lastResidual*: float64
    solveFailures*: int

  ThermalSystem*[T: SomeFloat] = object
    slots*: seq[ThermalSlot[T]]   ## indexed by BodyHandle.index
    count*: int
    ambient*: float64
    environment*: bool            ## convection and radiation to ambient enabled
    ledger*: ThermalLedger
    # Per-step scratch (transient, never serialized)
    preE*: seq[float64]
    preLin*, preAng*: seq[Vec3[T]]
    preForced*: seq[bool]
    slotOfDense*: seq[int32]
    nodeOfDense*: seq[int32]
    uf*: seq[int32]
    compQ*, compW*: seq[float64]
    compBad*, compTouched*: seq[bool]
    contactW*: seq[float64]
    nodes*: seq[HeatNode[float64]]
    edges*: seq[HeatEdge[float64]]
    heat*: HeatScratch[float64]

func defaultThermalMaterial*[T: SomeFloat](): ThermalMaterial[T] =
  ## Structural steel: c_p 490, k 45, rho 7850, emissivity 0.3, h 10, E 200 GPa, nu 0.3.
  ThermalMaterial[T](heatCapacity: T(490), conductivity: T(45), density: T(7850), emissivity: T(0.3),
                     convectionCoeff: T(10), youngsModulus: T(200e9), poisson: T(0.3),
                     flatContactRadius: T(0.01))

func initThermalSystem*[T: SomeFloat](): ThermalSystem[T] =
  ThermalSystem[T](ambient: 293.15, environment: true, ledger: ThermalLedger(lastConverged: true))
