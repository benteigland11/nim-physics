import std/[math, unittest]
import heightfield3d_lib

proc runSuite[T: SomeFloat](label: string) =
  suite "HeightField3D (" & label & ")":
    test "O(1) cell query, DDA raycast, and analytical active edges":
      let nx = 9
      let nz = 9
      var heights = newSeq[T](nx * nz)
      for iz in 0 ..< nz:
        for ix in 0 ..< nx:
          heights[iz * nx + ix] = T(0.3) * sin(T(ix) * T(0.5)) * cos(T(iz) * T(0.5))
      let hf = initHeightField(nx, nz, T(1), T(1), heights, vec3(T(-4), T(0), T(-4)))
      let q = queryAabbCells(hf, aabb3d(vec3(T(-0.5), T(-1), T(-0.5)), vec3(T(0.5), T(1), T(0.5))))
      check q.valid
      check q.minCx == 3'i32 and q.maxCx == 4'i32
      check q.minCz == 3'i32 and q.maxCz == 4'i32

      let hit = raycastHeightField(hf, vec3(T(0.25), T(4), T(0.25)), vec3(T(0), T(-8), T(0)))
      check hit.hit
      check hit.normal.y > T(0.5)

      # Flat field interior cell has 0 active edges
      var flatH = newSeq[T](16)
      let flatHf = initHeightField(4, 4, T(1), T(1), flatH)
      check activeEdgeMaskAt(flatHf, 1'i32, 1'i32, false) == 0'u8
      check activeEdgeMaskAt(flatHf, 1'i32, 1'i32, true) == 0'u8
      check (activeEdgeMaskAt(flatHf, 0'i32, 0'i32, false) and HfActiveEdge01) != 0'u8

runSuite[float32]("float32")
runSuite[float64]("float64")
