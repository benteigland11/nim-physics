import std/[unittest, math]
import pressure_field_contact3d_lib

proc rotZX[T: SomeFloat](angle: float64): array[3, PfVec[T]] =
  ## Columns of a rotation about the x axis by angle.
  let c = T(cos(angle))
  let s = T(sin(angle))
  [pfv(T(1), T(0), T(0)), pfv(T(0), c, s), pfv(T(0), -s, c)]

proc gridBoxForce[T: SomeFloat](E: T; half: PfVec[T]; rot: array[3, PfVec[T]]; pos, n: PfVec[T];
                                offset: T; cells: int): float64 =
  ## Midpoint grid over a square on the plane, restricted to points inside the box.
  let (u1, u2) = orthonormalBasis(n)
  let o = vadd(pos, vscale(n, offset - vdot(n, pos)))
  let L = 2.0 * float64(max(half[0], max(half[1], half[2]))) * 1.8
  let hcell = 2.0 * L / float64(cells)
  for i in 0 ..< cells:
    for j in 0 ..< cells:
      let a = -L + (float64(i) + 0.5) * hcell
      let b = -L + (float64(j) + 0.5) * hcell
      let x = vadd(o, vadd(vscale(u1, T(a)), vscale(u2, T(b))))
      let d = vsub(x, pos)
      let xl = pfv(vdot(rot[0], d), vdot(rot[1], d), vdot(rot[2], d))
      result += float64(boxPressure(E, half, xl)) * hcell * hcell

template forBoth(body: untyped) =
  block:
    type F {.inject.} = float64
    body
  block:
    type F {.inject.} = float32
    body

suite "Pressure Field Contact3D":
  test "fields are zero on the surface and maximal inside":
    forBoth:
      check spherePressure(F(100), F(2), pfv(F(0), F(0), F(0))) == F(100)
      check spherePressure(F(100), F(2), pfv(F(2), F(0), F(0))) == F(0)
      check abs(boxPressure(F(10), pfv(F(1), F(2), F(3)), pfv(F(0), F(0), F(0))) - F(10)) < F(1e-6)
      check boxPressure(F(10), pfv(F(1), F(2), F(3)), pfv(F(1), F(0), F(0))) == F(0)

  test "sphere vs plane rho rule matches the closed form":
    forBoth:
      let tol = (when F is float32: 2e-3 else: 1e-3)
      for dr in [0.002, 0.02, 0.2, 0.5]:
        let r = F(0.05)
        let d = F(dr) * r
        let q = sphereVsPlanePatch(F(1e6), r, pfv(F(0), F(0), r - d), pfv(F(0), F(0), F(1)), F(0))
        let exact = sphereHalfspaceForce(F(1e6), r, d)
        check abs(float64(q.force) / float64(exact) - 1.0) <= tol
        check q.count == 128
        check vnorm(q.moment) <= F(1e-4) * q.force * r

  test "face-down box partition is exact":
    forBoth:
      let tol = (when F is float32: 1e-5 else: 1e-9)
      for (E, h, d) in [(1e6, [0.1, 0.1, 0.1], 0.01), (1e6, [0.2, 0.1, 0.05], 0.02), (1e5, [0.3, 0.05, 0.2], 0.04)]:
        let half = pfv(F(h[0]), F(h[1]), F(h[2]))
        let rot = [pfv(F(1), F(0), F(0)), pfv(F(0), F(1), F(0)), pfv(F(0), F(0), F(1))]
        let q = boxVsPlanePatch(F(E), half, rot, pfv(F(0), F(0), half[2] - F(d)), pfv(F(0), F(0), F(1)), F(0))
        let exact = boxFaceDownForce(F(E), half, F(d))
        check abs(float64(q.force) / float64(exact) - 1.0) <= tol
        check abs(float64(q.depth) - d) <= 1e-6

  test "tilted box agrees with a fine grid":
    forBoth:
      for deg in [5.0, 15.0, 30.0]:
        let half = pfv(F(0.1), F(0.08), F(0.06))
        let rot = rotZX[F](deg * PI / 180.0)
        let n = pfv(F(0), F(0), F(1))
        let ext = abs(rot[1][2]) * half[1] + abs(rot[2][2]) * half[2]
        let pos = pfv(F(0.01), F(-0.02), ext - F(0.01))
        let q = boxVsPlanePatch(F(1e6), half, rot, pos, n, F(0))
        let refF = gridBoxForce(F(1e6), half, rot, pos, n, F(0), 1024)
        check abs(float64(q.force) / refF - 1.0) <= 5e-3

  test "clip polygon bounds the patch":
    forBoth:
      let half = pfv(F(0.1), F(0.1), F(0.1))
      let rot = [pfv(F(1), F(0), F(0)), pfv(F(0), F(1), F(0)), pfv(F(0), F(0), F(1))]
      let clip = [pfv(F(0), F(-1), F(0)), pfv(F(1), F(-1), F(0)), pfv(F(1), F(1), F(0)), pfv(F(0), F(1), F(0))]
      let full = boxVsPlanePatch(F(1e6), half, rot, pfv(F(0), F(0), F(0.09)), pfv(F(0), F(0), F(1)), F(0))
      let halfP = boxVsPlanePatch(F(1e6), half, rot, pfv(F(0), F(0), F(0.09)), pfv(F(0), F(0), F(1)), F(0), clip)
      check abs(float64(halfP.force) / float64(full.force) - 0.5) <= 1e-5
      check abs(float64(halfP.area) / float64(full.area) - 0.5) <= 1e-5

  test "equal sphere pair matches the bisector closed form":
    forBoth:
      for d in [0.002, 0.01]:
        let r = F(0.05)
        let q = sphereVsSpherePatch(F(1e6), r, pfv(F(0), F(0), F(0)), F(1e6), r, pfv(F(0), F(0), F(2) * r - F(d)))
        let exact = equalSpherePairForce(F(1e6), r, F(d))
        check abs(float64(q.force) / float64(exact) - 1.0) <= 1e-3

  test "unequal sphere pair matches the oracle":
    forBoth:
      for (E1, r1, E2, r2, d) in [(1e6, 0.05, 1e5, 0.05, 0.002), (1e6, 0.05, 1e7, 0.02, 0.002), (1e5, 0.1, 1e6, 0.03, 0.004)]:
        let D = r1 + r2 - d
        let q = sphereVsSpherePatch(F(E1), F(r1), pfv(F(0), F(0), F(0)), F(E2), F(r2), pfv(F(D), F(0), F(0)))
        let oracle = sphereSphereForceOracle(E1, r1, E2, r2, D)
        check abs(float64(q.force) / oracle - 1.0) <= 2e-3

  test "separated shapes give empty patches":
    forBoth:
      let q1 = sphereVsPlanePatch(F(1e6), F(0.05), pfv(F(0), F(0), F(0.06)), pfv(F(0), F(0), F(1)), F(0))
      check q1.count == 0 and q1.force == F(0)
      let q2 = sphereVsSpherePatch(F(1e6), F(0.05), pfv(F(0), F(0), F(0)), F(1e6), F(0.05), pfv(F(0.2), F(0), F(0)))
      check q2.count == 0

  test "margin preserves the force and area of an overlapping box":
    forBoth:
      let tol = (when F is float32: 1e-5 else: 1e-9)
      let rot = [pfv(F(1), F(0), F(0)), pfv(F(0), F(1), F(0)), pfv(F(0), F(0), F(1))]
      let half = pfv(F(0.1), F(0.1), F(0.1))
      for d in [F(0.000025), F(0.002), F(0.02)]:
        let pos = pfv(F(0), F(0), half[2] - d)
        let q0 = boxVsPlanePatch(F(1e6), half, rot, pos, pfv(F(0), F(0), F(1)), F(0))
        let q1 = boxVsPlanePatch(F(1e6), half, rot, pos, pfv(F(0), F(0), F(1)), F(0), margin = F(0.002725))
        # The stored position rounds the depth; compare with the depth actually represented.
        let actualDepth = float64(half[2]) - float64(pos[2])
        let exact = boxFaceDownForce(float64(F(1e6)), pfv(float64(half[0]), float64(half[1]), float64(half[2])), actualDepth)
        check abs(float64(q1.force) / exact - 1.0) <= tol
        check abs(float64(q1.force) / float64(q0.force) - 1.0) <= tol
        check abs(float64(q1.area) / float64(q0.area) - 1.0) <= tol
        check abs(float64(q1.area) - 4.0 * float64(half[0]) * float64(half[1])) <= tol
        check vnorm(vsub(q1.centroid, q0.centroid)) <= F(tol)
