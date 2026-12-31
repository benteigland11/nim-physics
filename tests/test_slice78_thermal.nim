## Build Slice 78 (Notes 311/312): thermal rigid bodies — gates S78-1..10 in float64 and float32 through step().
import std/unittest
import nim_physics
import ./slice78_gates

suite "Slice 78 thermal float64":
  test "S78-1 lumped cooling": gateCooling78[float64]()
  test "S78-2 contact equilibrium": (gateEquilibrium78[float64](400.0, 110e9, 0.2, "Al-Cu"); gateEquilibrium78[float64](0.25, 0.5e9, 0.002, "Al-PTFE"))
  test "S78-3 brake": gateBrake78[float64]()
  test "S78-4 bounce": gateBounce78[float64]()
  test "S78-5 pile ledger": gateLedger78[float64]()
  test "S78-6 ineligible component": gateIneligible78[float64]()
  test "S78-7 radiation": gateRadiation78[float64]()
  test "S78-8 stiff sweep": gateStiff78[float64]()
  test "S78-9 determinism": gateDeterminism78[float64]()
  test "S78-9 snapshot": gateSnapshot78[float64]()
  test "S78-10 off and allocations": gateOff78[float64]()

suite "Slice 78 thermal float32":
  test "S78-1 lumped cooling": gateCooling78[float32]()
  test "S78-2 contact equilibrium": (gateEquilibrium78[float32](400.0, 110e9, 0.2, "Al-Cu"); gateEquilibrium78[float32](0.25, 0.5e9, 0.002, "Al-PTFE"))
  test "S78-3 brake": gateBrake78[float32]()
  test "S78-4 bounce": gateBounce78[float32]()
  test "S78-5 pile ledger": gateLedger78[float32]()
  test "S78-6 ineligible component": gateIneligible78[float32]()
  test "S78-7 radiation": gateRadiation78[float32]()
  test "S78-8 stiff sweep": gateStiff78[float32]()
  test "S78-9 determinism": gateDeterminism78[float32]()
  test "S78-9 snapshot": gateSnapshot78[float32]()
  test "S78-10 off and allocations": gateOff78[float32]()
