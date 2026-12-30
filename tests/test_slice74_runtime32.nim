## Build Slice 74 (Note 295): runtime gates.
import std/[math, strformat, random, unittest]
import nim_physics
import ../examples/tendon_crane
import std/[os, strutils]
import cg/universal_binary_codec_nim/src/binary_codec_lib as cgCodec74
import ./slice71_world_trace
import ./slice74_common

when not declared(T):
  type T = float32

include ./slice74_mechanics_more
include ./slice74_dynamics_gates
include ./slice74_runtime_gates

suite "Slice 74 tendon runtime":
  test "S74-11 validation, lifecycle, CoM and rollback":
    let r = gateLifecycle[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-12 team and island dispatch":
    let r = gateParallel[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-12 sleeping and waking":
    let r = gateSleeping[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-13 warm start and relaxation":
    let r = gateWarm[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-14 determinism, transformation and precision":
    let r = gateDeterminism[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-15 snapshots and backward compatibility":
    let r = gateSnapshots[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

