## Build Slice 74 (Note 295): mechanics gates.
import std/[math, strformat, random, unittest]
import nim_physics
import ./slice74_common

when not declared(T):
  type T = float64

include ./slice74_mechanics_gates
include ./slice74_mechanics_more

suite "Slice 74 tendon mechanics":
  test "S74-1 geometry and Jacobians":
    let r = gateGeometry[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-2 side selection and degeneracies":
    let r = gateSides[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-3 elastic equilibrium and oscillation":
    let r = gateElastic[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-4 hard cables and analytical pulleys":
    let r = gateHard[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-5 fixed tendons":
    let r = gateFixed[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

