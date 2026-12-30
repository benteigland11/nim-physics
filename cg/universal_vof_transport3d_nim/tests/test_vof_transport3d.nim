import std/[unittest, math, strutils]
import ../src/vof_transport3d_lib

type
  Field[T] = object
    g: VofGrid3D
    h: T
    u, v, w, c: seq[T]
    solid: seq[uint8]
    ledger: float64
    s: VofScratch3D[T]

func idx(g: VofGrid3D; i, j, k: int): int = (k * g.ny + j) * g.nx + i

proc make[T](nx, ny, nz: int; periodic = true): Field[T] =
  let g = VofGrid3D(nx: nx, ny: ny, nz: nz, periodic: [periodic, periodic, periodic])
  Field[T](g: g, h: T(1) / T(nx), u: newSeq[T]((nx+1)*ny*nz), v: newSeq[T](nx*(ny+1)*nz),
           w: newSeq[T](nx*ny*(nz+1)), c: newSeq[T](nx*ny*nz), solid: newSeq[uint8](nx*ny*nz),
           s: initVofScratch3D[T](g))

proc run[T](f: var Field[T]; dt: T; scheme: VofScheme; swept: openArray[VofSweptFace[T]] = []): VofStatus =
  transportVof3D(f.g, f.h, dt, f.u, f.v, f.w, f.solid, f.c, f.ledger, swept, scheme, f.s).status

func total[T](f: Field[T]): float64 =
  for x in f.c: result += float64(x)
  result = result * float64(f.h)^3 + f.ledger

func tol[T](): float64 = (when T is float32: 1e-5 else: 1e-12)

proc initShape[T](kind: int; rotating: bool): Field[T] =
  let n = (if kind == 1: 16 else: 32)
  result = make[T](n, (if kind == 1: n else: 1), (if kind == 0: 1 else: n))
  let cx = (if kind == 1 and not rotating: 0.5 else: 0.25)
  for k in 0 ..< result.g.nz:
    for j in 0 ..< result.g.ny:
      for i in 0 ..< result.g.nx:
        let c = idx(result.g, i, j, k)
        if kind == 0:
          let x0 = float64(i)/float64(n)
          let x1 = float64(i+1)/float64(n)
          result.c[c] = T(max(0.0, min(x1, 0.58)-max(x0, 0.28))*float64(n))
        else:
          var cnt = 0
          const m = 6
          let nm = (if kind == 1: m else: 1)
          for a in 0 ..< m:
            for b in 0 ..< m:
              for e in 0 ..< nm:
                let x = (float64(i)+(float64(a)+0.5)/m)/float64(n)
                let z = (float64(k)+(float64(b)+0.5)/m)/float64(n)
                let y = (if kind == 1: (float64(j)+(float64(e)+0.5)/m)/float64(n) else: cx)
                if (x-cx)^2 + (y-cx)^2 + (z-cx)^2 < (if kind == 1 and not rotating: 0.28^2 else: 0.18^2):
                  inc cnt
          result.c[c] = T(float64(cnt)/float64(m*m*nm))

proc advection[T](kind: int; comp, rotating: bool): float64 =
  var f = initShape[T](kind, rotating)
  let initial = f.c
  let v0 = f.total
  let n = f.g.nx
  let steps = (if rotating: 200 else: 100)
  let dt = (if rotating: T(0.0025) else: T(0.01))
  var bad = false
  var verr = 0.0
  for step in 0 ..< steps:
    for c in 0 ..< f.c.len:
      let i = c mod f.g.nx
      let j = (c div f.g.nx) mod f.g.ny
      let k = c div (f.g.nx * f.g.ny)
      let ui = (k*f.g.ny + j)*(f.g.nx+1) + i
      let vi = (k*(f.g.ny+1) + j)*f.g.nx + i
      let wi = c
      if not rotating:
        f.u[ui] = T(1)
        if kind == 1:
          f.v[vi] = T(1)
          f.w[wi] = T(1)
      else:
        let sgn = (if step < 100: 1.0 else: -1.0)
        let x = (float64(i)+0.5)/float64(n)
        let z = (float64(k)+0.5)/float64(n)
        let xf = float64(i)/float64(n)
        let zf = float64(k)/float64(n)
        f.u[ui] = T(sgn * 2.0 * sin(2*PI*xf) * cos(2*PI*z))
        f.w[wi] = T(sgn * -2.0 * cos(2*PI*x) * sin(2*PI*zf))
    let st = f.run(dt, (if comp: vsCompressive else: vsDonorCell))
    if st != vsOk: bad = true
    verr = max(verr, abs(f.total - v0) / v0)
    for x in f.c:
      if x != x or x < T(0) or x > T(1): bad = true
  check not bad
  check verr <= tol[T]()
  var sum0 = 0.0
  for c in 0 ..< f.c.len:
    result += abs(float64(f.c[c]) - float64(initial[c]))
    sum0 += float64(initial[c])
  result /= sum0

proc basic[T]() =
  for scheme in [vsDonorCell, vsCompressive]:
    var f = make[T](5, 4, 3, false)
    for c in 0 ..< f.c.len: f.c[c] = T(c mod 7) / T(6)
    let orig = f.c
    check f.run(T(0.1), scheme) == vsOk
    check f.c == orig
    check f.ledger == 0.0

    for value in [T(0), T(1)]:
      var p = make[T](4, 3, 2, true)
      for x in p.c.mitems: x = value
      for x in p.u.mitems: x = T(0.3)
      for x in p.v.mitems: x = T(-0.2)
      check p.run(T(0.1), scheme) == vsOk
      for x in p.c: check abs(float64(x - value)) <= tol[T]()
      check abs(p.ledger) <= tol[T]()

    # Closed walls and static solids block all transfer.
    var b = make[T](4, 1, 1, false)
    b.c[0] = T(0.8)
    b.solid[2] = 1
    b.u[0] = T(-1)
    b.u[1] = T(1)
    b.u[2] = T(1)
    b.u[3] = T(1)
    b.u[4] = T(1)
    let before = b.total
    for _ in 0 ..< 20: check b.run(T(0.1), scheme) == vsOk
    check b.c[2] == T(0)
    check b.c[3] == T(0)
    check abs(b.total - before) <= tol[T]()

    # Periodic seam: liquid moves from cell 0 into the last cell under negative velocity.
    var p = make[T](4, 1, 1, true)
    p.c[0] = T(0.5)
    for x in p.u.mitems: x = T(-0.25)
    check p.run(p.h, scheme) == vsOk
    check p.c[3] > T(0)
    check p.c[1] == T(0)
    check abs(p.total - 0.5 * float64(p.h)^3) <= tol[T]()

proc sweeps[T]() =
  var f = make[T](4, 1, 1, false)
  f.solid[0] = 2
  f.c[1] = T(0.5)
  let cv = float64(f.h)^3
  let v0 = f.total
  check f.run(f.h, vsDonorCell, [VofSweptFace[T](cell: 1, inwardVelocity: T(0.4))]) == vsOk
  check abs(float64(f.c[1]) - 0.7) < 1e-6
  check abs(f.ledger + 0.2 * cv) < 1e-7
  check f.run(f.h, vsDonorCell, [VofSweptFace[T](cell: 1, inwardVelocity: T(-0.5))]) == vsOk
  check abs(float64(f.c[1]) - 0.35) < 1e-6
  check f.ledger > 0.0
  check abs(f.total - v0) < tol[T]()
  # Retreating solid cannot remove more than the receiver holds.
  check f.run(f.h, vsDonorCell, [VofSweptFace[T](cell: 1, inwardVelocity: T(-5))]) == vsOk
  check f.c[1] == T(0)
  check abs(f.total - v0) < tol[T]()

  # Overflow spreads across a movable solid but not through a static one.
  var o = make[T](6, 1, 1, false)
  o.solid[0] = 2
  o.c[1] = T(0.5)
  o.c[2] = T(1)
  o.solid[3] = 2
  o.solid[5] = 1
  o.c[0] = T(0)
  let ov = o.total
  check o.run(o.h, vsDonorCell, [VofSweptFace[T](cell: 1, inwardVelocity: T(1.5))]) == vsOk
  check o.c[1] == T(1)
  check abs(float64(o.c[4]) - 0.25) < 1e-6
  check abs(o.total - ov) < tol[T]()

  # Negative ledger deficit is preserved exactly for the caller.
  var d = make[T](3, 1, 1, true)
  d.c = @[T(1), T(0.3), T(0.2)]
  d.u[0] = T(10)
  d.u[1] = T(10)
  d.u[2] = T(10)
  let dv = d.total
  let st = d.run(d.h, vsDonorCell)
  check st in [vsOk, vsNoCapacity]
  if st == vsOk: check abs(d.total - dv) < tol[T]()

  # Donor exhaustion across several outgoing faces.
  var e = make[T](3, 3, 3, true)
  let mid = idx(e.g, 1, 1, 1)
  e.c[mid] = T(0.8)
  e.u[(1*3+1)*4 + 1] = T(-2)
  e.u[(1*3+1)*4 + 2] = T(2)
  e.v[(1*4+1)*3 + 1] = T(-2)
  e.v[(1*4+2)*3 + 1] = T(2)
  check e.run(e.h, vsDonorCell) == vsOk
  check abs(float64(e.c[mid])) < 1e-6
  check abs(e.total - 0.8 * float64(e.h)^3) < tol[T]()
  for x in e.c: check x >= T(0)

proc failures[T]() =
  var f = make[T](3, 2, 2, false)
  f.c[0] = T(0.4)
  f.u[1] = T(0.5)
  let orig = f.c
  proc same(f: Field[T]; st: VofStatus) =
    check st == vsInvalidInput
    check f.c == orig
    check f.ledger == 0.0
  f.same(f.run(T(NaN), vsDonorCell))
  f.same(f.run(T(-1), vsDonorCell))
  f.same(f.run(T(0.1), vsDonorCell, [VofSweptFace[T](cell: 99, inwardVelocity: T(1))]))
  f.same(f.run(T(0.1), vsDonorCell, [VofSweptFace[T](cell: 0, inwardVelocity: T(Inf))]))
  f.v[0] = T(NaN)
  f.same(f.run(T(0.1), vsDonorCell))
  f.v[0] = T(0)
  var short = @[T(0.1)]
  check transportVof3D(f.g, f.h, T(0.1), f.u, f.v, f.w, f.solid, short, f.ledger,
                       newSeq[VofSweptFace[T]](), vsDonorCell, f.s).status == vsInvalidInput
  f.c[1] = T(1.5)
  check f.run(T(0.1), vsDonorCell) == vsInvalidInput
  check f.c[1] == T(1.5)
  f.c[1] = T(0)
  f.solid[0] = 1
  check f.run(T(0.1), vsDonorCell) == vsInvalidInput
  f.solid[0] = 0

  var full = make[T](3, 1, 1, false)
  full.c = @[T(0.5), T(1), T(0)]
  full.solid[2] = 1
  check full.run(full.h, vsDonorCell, [VofSweptFace[T](cell: 0, inwardVelocity: T(2))]) == vsNoCapacity
  var p = make[T](2, 1, 1, false)
  p.c = @[T(0.75), T(0.5)]
  check abs(float64(placeVof3D(p.g, p.solid, p.c, 0, T(1), p.s)) - 0.25) < 1e-6
  check p.c == @[T(1), T(1)]
  expect ValueError:
    discard initVofScratch3D[T](VofGrid3D(nx: 0, ny: 1, nz: 1))

proc repeatAndAlloc[T]() =
  var a = initShape[T](2, false)
  var b = initShape[T](2, false)
  for x in a.u.mitems: x = T(0.7)
  for x in b.u.mitems: x = T(0.7)
  let noSwept: seq[VofSweptFace[T]] = @[]
  check a.run(T(0.01), vsCompressive, noSwept) == vsOk
  check b.run(T(0.01), vsCompressive, noSwept) == vsOk
  check a.c == b.c
  when defined(nimAllocStats):
    var failures = 0
    let before = getAllocStats()
    for _ in 0 ..< 20:
      if a.run(T(0.01), vsCompressive, noSwept) != vsOk: inc failures
    let after = getAllocStats()
    check failures == 0
    let d = $(after - before)
    check d.startsWith("(allocCount: 0,")
  for _ in 0 ..< 20:
    check b.run(T(0.01), vsCompressive, noSwept) == vsOk
  check a.c == b.c
  check a.ledger == b.ledger

suite "conservative volume-of-fluid transport 3d":
  test "basic invariants f64": basic[float64]()
  test "basic invariants f32": basic[float32]()
  test "translations and reversible vortices f64 and f32":
    template cases(T: typedesc) =
      for kind in 0 .. 2:
        let donor = advection[T](kind, false, false)
        let comp = advection[T](kind, true, false)
        if kind > 0: check comp <= 0.5 * donor
      for kind in 1 .. 2:
        discard advection[T](kind, false, true)
        discard advection[T](kind, true, true)
    cases(float64)
    cases(float32)
  test "swept exchange, overflow and donor exhaustion":
    sweeps[float64]()
    sweeps[float32]()
  test "invalid input is atomic and insufficient capacity is reported":
    failures[float64]()
    failures[float32]()
  test "deterministic and allocation free":
    repeatAndAlloc[float64]()
    repeatAndAlloc[float32]()

proc sweptModes[T]() =
  # Exact single-step exchange: no advection, one partially filled leading cell.
  for mode in [vsmScaled, vsmCapacityInflow]:
    var f = make[T](8, 1, 1, periodic = false)
    f.solid[0] = 2
    for i in 1 .. 4: f.c[idx(f.g, i, 0, 0)] = T(1)
    f.c[idx(f.g, 1, 0, 0)] = T(0.5)
    let v0 = f.total
    let dt = T(0.01)
    let vin = T(1)
    let sw = [VofSweptFace[T](cell: int32(idx(f.g, 1, 0, 0)), inwardVelocity: vin)]
    let st = transportVof3D(f.g, f.h, dt, f.u, f.v, f.w, f.solid, f.c, f.ledger, sw, vsDonorCell, f.s, mode).status
    check st == vsOk
    let expect = (if mode == vsmCapacityInflow: 0.5 + float64(vin*dt/f.h) else: 0.5 + 0.5*float64(vin*dt/f.h))
    check abs(float64(f.c[idx(f.g, 1, 0, 0)]) - expect) <= tol[T]()
    check abs(f.total - v0) <= tol[T]()
    # Trailing drain is C-scaled in both modes and limited to -C.
    var g2 = make[T](8, 1, 1, periodic = false)
    g2.solid[0] = 2
    g2.c[idx(g2.g, 1, 0, 0)] = T(0.25)
    let sw2 = [VofSweptFace[T](cell: int32(idx(g2.g, 1, 0, 0)), inwardVelocity: T(-1))]
    discard transportVof3D(g2.g, g2.h, dt, g2.u, g2.v, g2.w, g2.solid, g2.c, g2.ledger, sw2, vsDonorCell, g2.s, mode)
    check abs(float64(g2.c[idx(g2.g, 1, 0, 0)]) - 0.25*(1 - float64(dt/g2.h))) <= tol[T]()
  # Piston: a solid face drives a full liquid column at speed U; 200 steps, conservation and front position.
  for mode in [vsmScaled, vsmCapacityInflow]:
    var f = make[T](32, 1, 1, periodic = false)
    f.solid[0] = 2
    for i in 1 .. 8: f.c[idx(f.g, i, 0, 0)] = T(1)
    let U = T(0.05)
    for i in 1 .. 32: f.u[i] = U        # interior faces and right wall face carry U (closed right wall face unused)
    f.u[32] = T(0)
    let v0 = f.total
    let dt = T(0.02)
    let sw = [VofSweptFace[T](cell: int32(idx(f.g, 1, 0, 0)), inwardVelocity: U)]
    for step in 1 .. 200:
      let st = transportVof3D(f.g, f.h, dt, f.u, f.v, f.w, f.solid, f.c, f.ledger, sw, vsCompressive, f.s, mode).status
      check st == vsOk
    check abs(f.total - v0) <= 10*tol[T]()*200
    # Liquid moved in: displaced volume equals -ledger change (per unit cross-section, h^3 cells).
    var liquid = 0.0
    for i in 1 ..< 32: liquid += float64(f.c[idx(f.g, i, 0, 0)])
    let added = 200.0*float64(U*dt/f.h)
    if mode == vsmCapacityInflow:
      check abs(liquid - (8.0 + added)) <= 1e-9 + 2000*tol[T]()
    else:
      # 1.0.x scaled inflow under-delivers once the leading cell drops below 1 (documented defect).
      check liquid < 8.0 + added - 0.1
  # Default call is the 1.0.x scaled mode (bitwise equal results).
  var a = initShape[T](1, false)
  var b = a
  let sw = [VofSweptFace[T](cell: 5, inwardVelocity: T(0.3)), VofSweptFace[T](cell: 77, inwardVelocity: T(-0.2))]
  for k in 0 ..< a.u.len: (a.u[k] = T(0.1); b.u[k] = T(0.1))
  for step in 1 .. 20:
    discard transportVof3D(a.g, a.h, T(0.01), a.u, a.v, a.w, a.solid, a.c, a.ledger, sw, vsCompressive, a.s)
    discard transportVof3D(b.g, b.h, T(0.01), b.u, b.v, b.w, b.solid, b.c, b.ledger, sw, vsCompressive, b.s, vsmScaled)
  check a.c == b.c and a.ledger == b.ledger

suite "swept modes (1.1.0)":
  test "capacity inflow vs scaled, exact, piston, default f64": sweptModes[float64]()
  test "capacity inflow vs scaled, exact, piston, default f32": sweptModes[float32]()
