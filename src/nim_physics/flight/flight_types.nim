## Common types for six-degree-of-freedom flight. Public units are SI, radians and seconds.
import ../math/vec3
import std/math
import cg/universal_finite_check_nim/src/finite_check_lib


type
  FlightError* = object of ValueError
  BoundaryPolicy* = enum bpClampFlag, bpStrict
  FlightFlag* = enum
    ffAlpha, ffBeta, ffElevator, ffAileron, ffRudder, ffThrottle,
    ffAtmosphere, ffEngineAltitude, ffMach, ffLowSpeed, ffAttitude,
    ffControlSaturated, ffContact
  FlightFlags* = set[FlightFlag]
  ProvenanceKind* = enum pkPublished, pkReduced, pkDerived, pkProposed
  DataProvenance* = object
    source*, revision*, sha256*, license*, attribution*: string
    kind*: ProvenanceKind
  FlightControlMode* = enum fcmDirect, fcmDirectBypassActuators, fcmAutopilot
  FlightLoadMode* = enum flmFull, flmRigidOnly   ## flmRigidOnly: zero aero, thrust and engine torque
  FlightCommand*[T: SomeFloat] = object
    throttle*: T                    ## 0..1
    elevator*, aileron*, rudder*: T ## rad

const
  FlightFeet* = 0.3048
  FlightPounds* = 0.45359237
  FlightPoundForce* = 0.45359237 * 9.80665
  FlightInertiaUnit* = 1.3558179483314
  FlightDensityUnit* = 515.3788183932

proc failFlight*(message: string) {.noreturn, noinline.} =
  raise newException(FlightError, message)

func checkFlight*(ok: bool; message: string) {.inline.} =
  if not ok: failFlight(message)

func finiteVec*[T: SomeFloat](v: Vec3[T]): bool {.inline.} =
  allFinite3(v.x, v.y, v.z)

func finiteCommand*[T: SomeFloat](c: FlightCommand[T]): bool {.inline.} =
  allFinite4(c.throttle, c.elevator, c.aileron, c.rudder)

func degOf*[T: SomeFloat](x: T): T {.inline.} = x * T(180.0 / PI)
func radOf*[T: SomeFloat](x: T): T {.inline.} = x * T(PI / 180.0)

func component*[T: SomeFloat](v: Vec3[T]; i: int): T {.inline.} =
  case i
  of 0: v.x
  of 1: v.y
  else: v.z

template assertFlightFloat*(F: typedesc) =
  static:
    doAssert F is (float32 or float64)
