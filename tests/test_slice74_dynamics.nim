## Build Slice 74 (Note 295): dynamics gates.
import std/[math, strformat, random, unittest]
import nim_physics
import ../examples/tendon_crane
import ./slice74_common

when not declared(T):
  type T = float64

include ./slice74_mechanics_more
include ./slice74_dynamics_gates

suite "Slice 74 tendon dynamics":
  test "S74-6 winch and muscle actuation":
    let r = gateActuation[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-7 slack damping and combined limits":
    let r = gateDamping[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-8 energy and momentum invariants":
    let r = gateInvariants[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-9 contacts, rupture and restitution":
    let r = gateContacts[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

  test "S74-10 adversarial sweep":
    let r = gateAdversarial[T]()
    for f in r.failures: echo "  FAIL ", f
    check r.failures.len == 0

