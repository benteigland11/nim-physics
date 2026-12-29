## Build Slice 70 free-surface gates (float64).
import std/unittest
import nim_physics
import ./slice70_free_surface_gates

suite "Slice 70 free surface float64":
  test "S70-1 transport and conservation": gate1[float64]()
  test "S70-2 hydrostatics": gate2[float64]()
  test "S70-3 standing waves": gate3[float64]()
  test "S70-4 dam break": gate4[float64]()
  test "S70-5 floating and sinking": gate5[float64]()
  test "S70-6 entry, displacement and wave push": gate6[float64]()
  test "S70-7 coupled exchange": gate7[float64]()
