## Build Slice 70 free-surface gates (float32).
import std/unittest
import nim_physics
import ./slice70_free_surface_gates

suite "Slice 70 free surface float32":
  test "S70-1 transport and conservation": gate1[float32]()
  test "S70-2 hydrostatics": gate2[float32]()
  test "S70-3 standing waves": gate3[float32]()
  test "S70-4 dam break": gate4[float32]()
  test "S70-5 floating and sinking": gate5[float32]()
  test "S70-6 entry, displacement and wave push": gate6[float32]()
  test "S70-7 coupled exchange": gate7[float32]()
