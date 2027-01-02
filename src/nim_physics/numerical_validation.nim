## World numerical validation types, diagnostics and atomic event recording.

import std/atomics
from cg/universal_finite_check_nim/src/finite_check_lib as cgFinite import nil

type
  NumericalPolicy* = enum
    npStrict = 0       ## default: raise NumericalError
    npSkipReported     ## step failures return normally and store the diagnostic
    npLegacyOff        ## opt out of all new validation checks

  NumericalPhase* = enum
    npPreStep, npPostStep, npApi, npCallback

  NumericalFault* = enum
    nfNone, nfNonFinite, nfOutOfRange, nfInvalidRotation,
    nfDegenerateCollision, nfRollbackUnavailable

  NumericalSubsystem* = enum
    nsNone, nsTime, nsConfig, nsBody, nsJoint,
    nsStaticMesh, nsHeightField, nsCompound,
    nsArticulation, nsGranular, nsMpm, nsEulerian,
    nsRod, nsEm, nsAero, nsVehicle, nsOrbital, nsMarine, nsMooring,
    nsPropulsion, nsFracture, nsCallback, nsCollision, nsFragment, nsTendon,
    nsFlight

  NumericalRollback* = enum
    nrNone, nrRestored, nrRestoreFailed

  NumericalDiagnostic* = object
    fault*: NumericalFault
    phase*: NumericalPhase
    subsystem*: NumericalSubsystem
    index*: int32       ## dense body index or subsystem/collection index; -1 if none
    subIndex*: int32    ## first nested sequence/array index; -1 if none
    handle*: uint64     ## packBodyHandle for nsBody and friction callbacks; otherwise 0
    field*: cstring     ## compile-time literal naming the checked field; nil/"" on success
    component*: cstring ## compile-time literal naming the leaf component; nil/"" if scalar
    rollback*: NumericalRollback

  NumericalError* = object of ValueError
    diagnostic*: NumericalDiagnostic

  NumericalConfig*[T: SomeFloat] = object
    policy*: NumericalPolicy
    maxMagnitude*: T    ## 0 disables; finite > 0 bounds selected kinematic state
    maxDt*: T           ## 0 disables; finite > 0 bounds a positive time step



  NumericalState*[T: SomeFloat] = object
    cfg*: NumericalConfig[T]
    last*: NumericalDiagnostic
    latched*: bool
    geometryDirty*: bool
    meshCount*, heightFieldCount*, compoundCount*: int
    callbackKey*, collisionKey*: Atomic[uint64]
    fragment*: NumericalDiagnostic
    granularFault*: NumericalDiagnostic
    freeSurfaceFault*: NumericalDiagnostic

func isFiniteBits*[T: SomeFloat](x: T): bool {.inline.} = cgFinite.isFiniteBits(x)
func allFinite3*[T: SomeFloat](x, y, z: T): bool {.inline.} = cgFinite.allFinite3(x, y, z)
func allFinite4*[T: SomeFloat](x, y, z, w: T): bool {.inline.} = cgFinite.allFinite4(x, y, z, w)
func firstBad*[T: SomeFloat](xs: openArray[T]): int {.inline.} = cgFinite.firstBad(xs)
func allFinite*[T: SomeFloat](xs: openArray[T]): bool {.inline.} = cgFinite.allFinite(xs)
func withinBound*[T: SomeFloat](x: T; bound: T): bool {.inline.} = cgFinite.withinBound(x, bound)
func firstOutside*[T: SomeFloat](xs: openArray[T]; bound: T): int {.inline.} = cgFinite.firstOutside(xs, bound)

func defaultNumericalConfig*[T: SomeFloat](): NumericalConfig[T] =
  NumericalConfig[T](policy: npStrict, maxMagnitude: T(0), maxDt: T(0))

func isOk*(d: NumericalDiagnostic): bool {.inline.} = d.fault == nfNone

func emptyText(s: cstring): bool {.inline.} = s == nil or s[0] == '\0'

func sameText(a, b: cstring): bool {.inline.} =
  if emptyText(a) or emptyText(b): return emptyText(a) and emptyText(b)
  var i = 0
  while a[i] == b[i]:
    if a[i] == '\0': return true
    inc i
  false

func `==*`(a, b: NumericalDiagnostic): bool =
  a.fault == b.fault and a.phase == b.phase and a.subsystem == b.subsystem and
    a.index == b.index and a.subIndex == b.subIndex and a.handle == b.handle and
    sameText(a.field, b.field) and sameText(a.component, b.component) and
    a.rollback == b.rollback

func describe*(d: NumericalDiagnostic): string =
  if d.fault == nfNone: return "ok"
  result = $d.phase & " " & $d.fault & " " & $d.subsystem & "[" & $d.index & "]."
  if not emptyText(d.field): result.add $d.field
  if d.subIndex >= 0: result.add "[" & $d.subIndex & "]"
  if not emptyText(d.component): result.add "." & $d.component
  case d.rollback
  of nrRestored: result.add " rolled back"
  of nrRestoreFailed: result.add " rollback failed"
  of nrNone: discard

func numericalDiagnostic*(fault: NumericalFault; phase: NumericalPhase; subsystem: NumericalSubsystem;
                          index: int; field: cstring; subIndex = -1; component: cstring = nil): NumericalDiagnostic =
  NumericalDiagnostic(fault: fault, phase: phase, subsystem: subsystem, index: int32(index),
                      subIndex: int32(subIndex), field: field, component: component)

proc raiseNumerical*(d: NumericalDiagnostic) {.noinline, noreturn.} =
  var e = newException(NumericalError, describe(d))
  e.diagnostic = d
  raise e

func badBit*[T: SomeFloat](x: T): uint64 {.inline.} =
  uint64(not cgFinite.isFiniteBits(x))

func hasNonFinite*[X](x: X): bool =
  when X is (float32 or float64):
    not isFiniteBits(x)
  elif X is (SomeOrdinal or string or pointer or proc or cstring):
    false
  elif X is distinct:
    false
  elif X is seq:
    when type(x[0]) is (float32 or float64):
      firstBad(x) >= 0
    else:
      block:
        var bad = false
        for i in 0 ..< x.len:
          if hasNonFinite(x[i]):
            bad = true
            break
        bad
  elif X is (array or openArray):
    block:
      var bad = false
      for v in items(x):
        if hasNonFinite(v):
          bad = true
          break
      bad
  elif X is (object or tuple):
    block:
      var bad = false
      for k, v in fieldPairs(x):
        if not bad:
          bad = hasNonFinite(v)
      bad
  else:
    false

func locateNonFinite*[X](x: X; d: var NumericalDiagnostic): bool =
  when X is (float32 or float64):
    not isFiniteBits(x)
  elif X is (SomeOrdinal or string or pointer or proc or cstring):
    false
  elif X is distinct:
    false
  elif X is seq:
    block:
      var found = false
      when type(x[0]) is (float32 or float64):
        let i = firstBad(x)
        if i >= 0:
          if d.subIndex < 0: d.subIndex = int32(i)
          found = true
      else:
        for i in 0 ..< x.len:
          if hasNonFinite(x[i]):
            if d.subIndex < 0: d.subIndex = int32(i)
            found = locateNonFinite(x[i], d)
            break
      found
  elif X is array:
    block:
      var found = false
      for i in low(X) .. high(X):
        if hasNonFinite(x[i]):
          if d.subIndex < 0: d.subIndex = int32(i)
          found = locateNonFinite(x[i], d)
          break
      found
  elif X is (object or tuple):
    block:
      var found = false
      for k, v in fieldPairs(x):
        if not found and hasNonFinite(v):
          found = locateNonFinite(v, d)
          if found and emptyText(d.component):
            d.component = cstring(k)
      found
  else:
    false

# ---- Collision event recorder ----
var collisionSink {.threadvar.}: ptr Atomic[uint64]

proc swapCollisionSink*(s: ptr Atomic[uint64]): ptr Atomic[uint64] {.inline, gcsafe.} =
  {.cast(gcsafe).}:
    result = collisionSink
    collisionSink = s

proc recordBoxBoxFallback*() {.noinline, gcsafe, noSideEffect.} =
  {.cast(gcsafe).}:
    {.cast(noSideEffect).}:
      if collisionSink != nil:
        collisionSink[].store(1'u64)

proc recordMinKey*(a: var Atomic[uint64]; key: uint64) =
  var cur = a.load()
  while cur == 0'u64 or key < cur:
    if a.compareExchange(cur, key):
      break

func callbackEventKey*(kind: uint64; first, second: int; component: uint64): uint64 =
  const mask = 0x0FFFFFFF'u64
  (kind shl 60) or ((uint64(first) and mask) shl 32) or ((uint64(second) and mask) shl 4) or component
