import std/[unittest, math, random]
import ../src/rigid_face_coupling_lib

proc voxelBall[T: SomeFloat](n: int; radius: float; h: T; bc: var BodyCoupling[T]): seq[uint8] =
  ## Cells of an n^3 grid whose centre lies in a ball at the grid centre; faces between an outside
  ## cell and an inside cell are added with r measured from the grid centre.
  result = newSeq[uint8](n * n * n)
  let c0 = n.float / 2.0
  template idx(i, j, k: int): int = i + n * (j + n * k)
  for k in 0 ..< n:
    for j in 0 ..< n:
      for i in 0 ..< n:
        let x = i.float + 0.5 - c0
        let y = j.float + 0.5 - c0
        let z = k.float + 0.5 - c0
        if x*x + y*y + z*z <= radius*radius: result[idx(i, j, k)] = 1
  bc.clearFaces()
  bc.area = h * h
  for k in 0 ..< n:
    for j in 0 ..< n:
      for i in 0 ..< n:
        if result[idx(i, j, k)] != 0: continue
        for axis in 0 .. 2:
          for dir in [-1, 1]:
            var q = [i, j, k]
            q[axis] += dir
            if q[0] < 0 or q[1] < 0 or q[2] < 0 or q[0] >= n or q[1] >= n or q[2] >= n: continue
            if result[idx(q[0], q[1], q[2])] == 0: continue
            var fc = [T(i.float + 0.5 - c0) * h, T(j.float + 0.5 - c0) * h, T(k.float + 0.5 - c0) * h]
            fc[axis] += T(0.5 * dir.float) * h
            bc.addFace(idx(i, j, k), axis, dir, fc)

proc randomInertia(r: var Rand): array[9, float] =
  ## Symmetric positive definite 3x3 (B^T B + I).
  var b: array[9, float]
  for x in b.mitems: x = r.rand(2.0) - 1.0
  for i in 0 .. 2:
    for j in 0 .. 2:
      var s = (if i == j: 1.0 else: 0.0)
      for k in 0 .. 2: s += b[3*k + i] * b[3*k + j]
      result[3*i + j] = s

suite "rigid face coupling":
  test "closed voxel ball: uniform value gives no force or torque":
    var bc: BodyCoupling[float]
    discard voxelBall(16, 4.0, 0.1, bc)
    check bc.faces.len > 0
    check bc.closedSurfaceResidual() <= 1e-12
    var p = newSeq[float](16 * 16 * 16)
    for x in p.mitems: x = 3.0
    let wr = bc.gatherWrench(p)
    for q in 0 .. 5: check abs(wr[q]) <= 1e-11

  test "open face set has a non-zero residual":
    var bc: BodyCoupling[float]
    discard voxelBall(16, 4.0, 0.1, bc)
    var kept: seq[CouplingFace[float]]
    for f in bc.faces:
      if not (f.axis == 2 and f.sign == 1): kept.add f
    bc.faces = kept
    check bc.closedSurfaceResidual() > 0.1

  test "linear field gives the buoyancy-like force of the enclosed voxel volume plus a shell":
    ## p = z sampled h/2 outside each face: F_z = -(V + h * A_proj) for a staircase body (probe Note).
    var bc: BodyCoupling[float]
    let h = 1.0
    let kind = voxelBall(16, 4.0, h, bc)
    var p = newSeq[float](16 * 16 * 16)
    var nvox = 0
    for k in 0 ..< 16:
      for j in 0 ..< 16:
        for i in 0 ..< 16:
          p[i + 16 * (j + 16 * k)] = k.float + 0.5 - 8.0
          if kind[i + 16 * (j + 16 * k)] != 0: inc nvox
    var aproj = 0
    for f in bc.faces:
      if f.axis == 2 and f.sign == 1: inc aproj
    let wr = bc.gatherWrench(p)
    check abs(wr[2] - (-(nvox.float + h * aproj.float))) <= 1e-9
    check abs(wr[0]) <= 1e-12 and abs(wr[1]) <= 1e-12
    for q in 3 .. 5: check abs(wr[q]) <= 1e-9

  test "J and J^T are adjoint and the low-rank term is symmetric PSD":
    var bc: BodyCoupling[float]
    let n = 12
    discard voxelBall(n, 3.0, 0.05, bc)
    var r = initRand(17)
    bc.invMass = 0.37
    bc.invInertiaWorld = randomInertia(r)
    # shift the centre of mass so torques are not symmetric
    for f in bc.faces.mitems:
      f.r[0] += 0.011; f.r[1] -= 0.007; f.r[2] += 0.003
    let nc = n * n * n
    var a = newSeq[float](nc)
    var b = newSeq[float](nc)
    for x in a.mitems: x = r.rand(2.0) - 1.0
    for x in b.mitems: x = r.rand(2.0) - 1.0
    var u: array[6, float]
    for x in u.mitems: x = r.rand(2.0) - 1.0
    let ja = bc.gatherWrench(a)
    var lhs = 0.0
    for q in 0 .. 5: lhs += ja[q] * u[q]
    var y = newSeq[float](nc)
    bc.scatterJT(u, 1.0, y)
    var rhs = 0.0
    for c in 0 ..< nc: rhs += a[c] * y[c]
    check abs(lhs - rhs) <= 1e-12 * max(1.0, abs(lhs))
    var ya = newSeq[float](nc)
    var yb = newSeq[float](nc)
    bc.applyLowRank(a, 2.0, ya)
    bc.applyLowRank(b, 2.0, yb)
    var ab = 0.0
    var ba = 0.0
    var aa = 0.0
    for c in 0 ..< nc:
      ab += b[c] * ya[c]; ba += a[c] * yb[c]; aa += a[c] * ya[c]
    check abs(ab - ba) <= 1e-11 * max(1.0, abs(ab))
    check aa >= 0.0

  test "low-rank term matches the dense J^T M^-1 J":
    var bc: BodyCoupling[float]
    let n = 8
    discard voxelBall(n, 2.0, 0.5, bc)
    var r = initRand(3)
    bc.invMass = 1.3
    bc.invInertiaWorld = randomInertia(r)
    let nc = n * n * n
    var p = newSeq[float](nc)
    for x in p.mitems: x = r.rand(2.0) - 1.0
    var y = newSeq[float](nc)
    bc.applyLowRank(p, 0.7, y)
    # dense: J is nc x 6
    var jt = newSeq[array[6, float]](nc)
    for f in bc.faces:
      let row = faceRow(f)
      for q in 0 .. 5: jt[f.cell][q] += bc.area * row[q]
    var wr: array[6, float]
    for c in 0 ..< nc:
      for q in 0 .. 5: wr[q] += jt[c][q] * p[c]
    let mw = bc.applyInvMass(wr)
    var err = 0.0
    for c in 0 ..< nc:
      var s = 0.0
      for q in 0 .. 5: s += jt[c][q] * mw[q]
      err = max(err, abs(0.7 * s - y[c]))
    check err <= 1e-12

  test "face velocity matches J^T u per unit area":
    var r = initRand(8)
    for axis in 0 .. 2:
      for sign in [-1, 1]:
        let f = CouplingFace[float](cell: 0, axis: int8(axis), sign: int8(sign),
                                    r: [r.rand(1.0), r.rand(1.0), r.rand(1.0)])
        var u: array[6, float]
        for x in u.mitems: x = r.rand(2.0) - 1.0
        let row = faceRow(f)
        var dot = 0.0
        for q in 0 .. 5: dot += row[q] * u[q]
        check abs(dot - sign.float * faceVelocity(f, u)) <= 1e-14

  test "float32 agrees with float64":
    var b64: BodyCoupling[float]
    var b32: BodyCoupling[float32]
    discard voxelBall(12, 3.0, 0.1, b64)
    discard voxelBall(12, 3.0, 0.1'f32, b32)
    check b64.faces.len == b32.faces.len
    b64.invMass = 0.5; b32.invMass = 0.5'f32
    b64.invInertiaWorld = [2.0, 0, 0, 0, 2.0, 0, 0, 0, 2.0]
    b32.invInertiaWorld = [2.0'f32, 0, 0, 0, 2.0, 0, 0, 0, 2.0]
    var p64 = newSeq[float](12 * 12 * 12)
    var p32 = newSeq[float32](12 * 12 * 12)
    for c in 0 ..< p64.len:
      p64[c] = sin(c.float * 0.37)
      p32[c] = float32(p64[c])
    let w64 = b64.gatherWrench(p64)
    let w32 = b32.gatherWrench(p32)
    for q in 0 .. 5: check abs(w64[q] - w32[q].float) <= 1e-5 * max(1.0, abs(w64[q]))

  test "empty face list is a no-op":
    var bc: BodyCoupling[float]
    bc.invMass = 1.0
    var y = [1.0, 2.0]
    bc.applyLowRank([5.0, 6.0], 1.0, y)
    check y == [1.0, 2.0]
    check bc.closedSurfaceResidual() == 0.0
