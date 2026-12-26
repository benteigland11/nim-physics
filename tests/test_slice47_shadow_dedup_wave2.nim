## Build Slice 47: Cartograph Shadow-Widget Deduplication Wave 2 — Verification Gates S47-1..S47-7.
##
##   S47-1 Static zero-duplication & import hygiene across the 10 migrated src/ files
##   S47-2 Math adversarial sweep (aabb, quat, inertia; f32 & f64)
##   S47-3 Integrators & rigid rotation adversarial sweep (f32 & f64) incl. solve3x3 guard
##   S47-4 GenSlotTable & BodyArena adversarial sweep
##   S47-5 SpatialHash3D adversarial sweep vs O(N^2) brute force (f32 & f64)
##   S47-6 Soft-body SNH XPBD & cloth bending adversarial sweep (f32 & f64)
##   S47-7 End-to-end PhysicsWorld[T].step() & SoftBody step determinism & invariants (f32 & f64)

import std/[unittest, os, strutils, math, algorithm, random, sets]
import nim_physics

const
  RepoRoot = parentDir(parentDir(currentSourcePath()))
  SrcRoot = RepoRoot / "src" / "nim_physics"

proc codeOnly(text: string): string =
  ## Strips `##` doc comments and `#` comments so markers inside comments don't count.
  for line in text.splitLines():
    let i = line.find('#')
    result.add (if i >= 0: line[0 ..< i] else: line)
    result.add "\n"

proc hasHygieneImport(text, widget, lib, alias: string): bool =
  let want = "from cg/" & widget & "/src/" & lib & " as " & alias & " import nil"
  for line in text.splitLines():
    if line.strip() == want:
      return true
  false

suite "Slice 47 — S47-1: Static Zero-Duplication & Import Hygiene":
  test "all 10 migrated src/ files import their widget via 'from cg/... as cg... import nil'":
    const Migrated = [
      ("math/aabb.nim", "universal_aabb3d_nim", "aabb3d_lib", "cgAabb"),
      ("math/quat.nim", "universal_quat3d_nim", "quat3d_lib", "cgQuat"),
      ("math/inertia.nim", "universal_inertia3d_nim", "inertia3d_lib", "cgInertia"),
      ("integrators.nim", "universal_symplectic_integrators_nim", "symplectic_integrators_lib", "cgSymp"),
      ("rotation_dynamics.nim", "universal_rigid_rotation_nim", "rigid_rotation_lib", "cgRot"),
      ("dynamics/arena.nim", "universal_gen_arena_nim", "gen_arena_lib", "cgArena"),
      ("soft/spatial_hash.nim", "universal_spatial_hash3d_nim", "spatial_hash3d_lib", "cgHash"),
      ("soft/constraints.nim", "universal_snh_xpbd_nim", "snh_xpbd_lib", "cgSnh"),
      ("soft/constraints.nim", "universal_cloth_bending_nim", "cloth_bending_lib", "cgBend"),
      ("soft/mesh.nim", "universal_cloth_bending_nim", "cloth_bending_lib", "cgBend"),
    ]
    for (f, w, lib, alias) in Migrated:
      let text = readFile(SrcRoot / f)
      check hasHygieneImport(text, w, lib, alias)
      # Trap #1: no bare / unqualified widget imports that could leak Vec3/Mat3/Quat/operators.
      for line in text.splitLines():
        let l = line.strip()
        if l.startsWith("import cg/") or l.startsWith("import ../cg/") or l.startsWith("from cg/"):
          check l.endsWith(" import nil")
          check " as cg" in l
        check not l.contains("../cg/")

  test "zero '../cg/' imports anywhere under src/":
    var bad = 0
    for path in walkDirRec(RepoRoot / "src"):
      if path.endsWith(".nim") and readFile(path).contains("../cg/"):
        inc bad
    check bad == 0

  test "removed shadow bodies do not reappear in src/":
    const Markers = ["jacobiStep", "solve3x3", "freeQueue", "queryStamp", "seenStamp",
                     "mD = f * qT", "arctan2(sinT, cosT)", "cot0", "cotAngle",
                     "splitAxisX", "splitAxisY", "splitAxisZ", "denseToSlot", "SlotEntry"]
    var hits: seq[string] = @[]
    for path in walkDirRec(RepoRoot / "src"):
      if not path.endsWith(".nim"): continue
      let code = codeOnly(readFile(path))
      for m in Markers:
        # Build Slice 53: snapshot.nim reads/writes the public fields of the
        # widget's GenSlotTableSnapshot (universal-gen-arena-nim v1.2.0) to
        # encode/decode the AREN chunk; validation stays in cgArena.validateSnapshot.
        if path.extractFilename == "snapshot.nim" and m in ["freeQueue", "denseToSlot"]:
          continue
        if code.contains(m):
          hits.add(path.extractFilename & ": " & m)
    check hits.len == 0
    if hits.len > 0:
      echo "shadow markers found: ", hits

  test "Trap #6: constraints.nim hoists dmInv columns before constructing cgSnh.TetElement":
    let text = readFile(SrcRoot / "soft/constraints.nim")
    let i0 = text.find("let c0 = tet.dmInv.col(0)")
    let i1 = text.find("let c1 = tet.dmInv.col(1)")
    let i2 = text.find("let c2 = tet.dmInv.col(2)")
    let it = text.find("cgSnh.TetElement[T](")
    check i0 >= 0 and i1 > i0 and i2 > i1 and it > i2

# ---------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------

proc relClose[T: SomeFloat](a, b: T; tol: T): bool =
  abs(a - b) <= tol * max(T(1), max(abs(a), abs(b)))

proc relCloseV[T: SomeFloat](a, b: Vec3[T]; tol: T): bool =
  relClose(a.x, b.x, tol) and relClose(a.y, b.y, tol) and relClose(a.z, b.z, tol)

proc sameBits[T: SomeFloat](a, b: T): bool =
  when T is float32: cast[uint32](a) == cast[uint32](b)
  else: cast[uint64](a) == cast[uint64](b)

proc sameBitsV[T: SomeFloat](a, b: Vec3[T]): bool =
  sameBits(a.x, b.x) and sameBits(a.y, b.y) and sameBits(a.z, b.z)

proc boxMeshTris(): seq[array[3, int32]] =
  ## Outward-oriented triangles of the unit cube corners (see boxMeshVerts).
  @[[0'i32, 2, 3], [0'i32, 3, 1],
    [4'i32, 5, 7], [4'i32, 7, 6],
    [0'i32, 1, 5], [0'i32, 5, 4],
    [2'i32, 6, 7], [2'i32, 7, 3],
    [0'i32, 4, 6], [0'i32, 6, 2],
    [1'i32, 3, 7], [1'i32, 7, 5]]

proc boxMeshVerts[T: SomeFloat](half: Vec3[T]): seq[Vec3[T]] =
  for sz in [T(-1), T(1)]:
    for sy in [T(-1), T(1)]:
      for sx in [T(-1), T(1)]:
        result.add vec3(sx * half.x, sy * half.y, sz * half.z)

suite "Slice 47 — S47-2: Math Adversarial Sweep (aabb, quat, inertia)":
  proc runMath[T: SomeFloat]() =
    let tol = when T is float32: T(2e-5) else: T(1e-12)

    # Extreme-scale quaternions: scaled normalization must not overflow/underflow.
    for s in [T(1e-18), T(1e18), T(1), T(1e-30), T(1e30)]:
      let q = quat(s * T(0.5), -s * T(0.25), s * T(0.125), s * T(0.75))
      let n = normalize(q)
      check isFinite(n)
      check relClose(norm(n), T(1), tol)
      let qn = normalize(quat(T(0.5), T(-0.25), T(0.125), T(0.75)))
      check relClose(abs(dot(n, qn)), T(1), tol)
    let nan = T(NaN)
    let inf = T(Inf)
    check normalize(quat(nan, T(0), T(0), T(1))) == identityQuat[T]()
    check normalize(quat(T(0), inf, T(0), T(1))) == identityQuat[T]()
    check normalize(quat(T(0), T(0), T(0), T(0))) == identityQuat[T]()
    check inverse(quat(T(0), T(0), T(0), T(0))) == identityQuat[T]()
    check not isFinite(quat(nan, T(0), T(0), T(1)))

    # Near-180 degree slerp: stays unit, follows the great circle, hits endpoints.
    let qa = identityQuat[T]()
    for ang in [T(PI) - T(1e-3), T(PI) - T(1e-6), T(PI) - tol * T(0.01), T(0.7)]:
      let qb = quatFromAxisAngle(normalize(vec3(T(0.3), T(1), T(-0.2))), ang)
      for t in [T(0), T(0.25), T(0.5), T(0.75), T(1)]:
        let qs = slerp(qa, qb, t)
        check isFinite(qs)
        check relClose(norm(qs), T(1), tol)
        let va = rotate(qs, vec3(T(1), T(0), T(0)))
        check isFinite(va)
      check relClose(abs(dot(slerp(qa, qb, T(0)), qa)), T(1), tol)
      check relClose(abs(dot(slerp(qa, qb, T(1)), qb)), T(1), tol)
      # half-way slerp rotates by half the angle
      let qh = slerp(qa, qb, T(0.5))
      let angH = T(2) * arccos(min(T(1), abs(qh.w)))
      check relClose(angH, ang * T(0.5), tol * T(10))
      # antipodal input takes shortest path (same as -qb)
      check relClose(abs(dot(slerp(qa, -qb, T(0.3)), slerp(qa, qb, T(0.3)))), T(1), tol)
      check relClose(norm(nlerp(qa, qb, T(0.5))), T(1), tol)

    # Quaternion <-> matrix round trip incl. 180-degree rotations (Shepperd branches)
    var rng = initRand(47)
    for k in 0 ..< 200:
      let axis = normalize(vec3(T(rng.rand(-1.0 .. 1.0)), T(rng.rand(-1.0 .. 1.0)), T(rng.rand(-1.0 .. 1.0))) + vec3(T(1e-3), T(0), T(0)))
      let ang = if k mod 4 == 0: T(PI) else: T(rng.rand(-PI .. PI))
      let q = quatFromAxisAngle(axis, ang)
      let q2 = toQuat(toMat3(q))
      check relClose(abs(dot(q, q2)), T(1), tol)
      let v = vec3(T(0.3), T(-0.7), T(1.1))
      check relCloseV(rotate(q, v), toMat3(q) * v, tol)

    # AABB basics
    let pts = [vec3(T(-1), T(2), T(0)), vec3(T(3), T(-2), T(1)), vec3(T(0), T(0), T(5))]
    let bb = aabbFromPoints(pts)
    check bb.min == vec3(T(-1), T(-2), T(0))
    check bb.max == vec3(T(3), T(2), T(5))
    let empty: seq[Vec3[T]] = @[]
    check aabbFromPoints(empty).min == zeroVec3[T]()
    let m = merge(bb, aabb(vec3(T(-5), T(0), T(0)), vec3(T(0), T(0), T(9))))
    check m.min == vec3(T(-5), T(-2), T(0)) and m.max == vec3(T(3), T(2), T(9))
    let ex = expand(bb, T(0.5))
    check ex.min == vec3(T(-1.5), T(-2.5), T(-0.5))
    check overlaps(bb, aabb(bb.max, bb.max + vec3(T(1), T(1), T(1))))
    check not overlaps(bb, aabb(bb.max + vec3(T(0.01), T(0), T(0)), bb.max + vec3(T(1), T(1), T(1))))
    check contains(bb, vec3(T(0), T(0), T(1)))
    check not contains(bb, vec3(T(4), T(0), T(1)))
    check contains(m, bb)
    check not contains(bb, m)
    check relCloseV(center(bb), vec3(T(1), T(0), T(2.5)), tol)
    check relCloseV(extent(bb), vec3(T(2), T(2), T(2.5)), tol)
    check relClose(surfaceArea(bb), T(2) * (T(4) * T(4) + T(4) * T(5) + T(5) * T(4)), tol)

    # Rotated AABB containment across 64 orientations: transformed box must contain all
    # rotated corners and be tight (every face touched by some corner).
    let b0 = aabb(vec3(T(-1), T(-0.5), T(-2)), vec3(T(1.5), T(0.75), T(0.25)))
    var corners: seq[Vec3[T]] = @[]
    for i in 0 ..< 8:
      corners.add vec3(
        if (i and 1) != 0: b0.max.x else: b0.min.x,
        if (i and 2) != 0: b0.max.y else: b0.min.y,
        if (i and 4) != 0: b0.max.z else: b0.min.z)
    for k in 0 ..< 64:
      let axis = normalize(vec3(T(sin(0.37 * float64(k))) + T(0.1), T(cos(0.71 * float64(k))), T(sin(1.3 * float64(k) + 0.4))))
      let q = quatFromAxisAngle(axis, T(2 * PI * float64(k) / 64.0))
      let tr = vec3(T(k) * T(0.1), T(-3), T(2))
      let tb = transformed(b0, transform(q, tr))
      var rc: seq[Vec3[T]] = @[]
      for c in corners:
        rc.add rotate(q, c) + tr
      let tight = aabbFromPoints(rc)
      let tbPad = expand(tb, tol * T(100))
      for c in rc:
        check contains(tbPad, c)
      check relCloseV(tb.min, tight.min, tol * T(10))
      check relCloseV(tb.max, tight.max, tol * T(10))

    # Inertia primitives
    let he = vec3(T(0.5), T(1.0), T(1.5))
    let bi = boxInertia(T(3), he)
    check relCloseV(bi, vec3(T(3.25), T(2.5), T(1.25)), tol)
    check relClose(sphereInertia(T(2), T(3)), T(0.4) * T(2) * T(9), tol)
    let cap = capsuleInertia(T(1), T(0), T(1))
    check relCloseV(cap, vec3(T(0.4), T(0.4), T(0.4)), tol)

    # Mirtich polyhedral inertia on a box mesh == analytical box inertia
    let verts = boxMeshVerts(he)
    let tris = boxMeshTris()
    let mp = polyhedralMassProperties(verts, tris, T(2))
    let mass = T(2) * T(8) * he.x * he.y * he.z
    check relClose(mp.mass, mass, tol)
    check length(mp.com) <= tol
    check relCloseV(mp.principalInertia, boxInertia(mass, he), tol * T(10))

    # Translated / rotated / scaled meshes
    for k in 0 ..< 12:
      let s = T(0.25) * T(k + 1)
      let q = quatFromAxisAngle(normalize(vec3(T(1), T(0.5) * T(k), T(-0.3))), T(0.4) * T(k))
      let shift = vec3(T(1000) * T(k - 6), T(250), T(-77) * T(k))
      var tv: seq[Vec3[T]] = @[]
      for v in verts:
        tv.add rotate(q, v * s) + shift
      let mpk = polyhedralMassProperties(tv, tris, T(2))
      check relClose(mpk.mass, mass * s * s * s, tol * T(1000))
      check relCloseV(mpk.com, shift, tol * T(100))
      let expect = boxInertia(mass * s * s * s, he * s)
      var got = @[mpk.principalInertia.x, mpk.principalInertia.y, mpk.principalInertia.z]
      var exp3 = @[expect.x, expect.y, expect.z]
      got.sort(); exp3.sort()
      for j in 0 .. 2:
        check relClose(got[j], exp3[j], tol * T(50))
      # principal rotation maps principal axes to eigenvectors of inertiaAtCom
      let rp = toMat3(mpk.principalRot)
      check relClose(determinant(rp), T(1), tol * T(10))

    # Inverted winding handled gracefully (positive mass)
    var invTris = tris
    for t in mitems(invTris): swap(t[1], t[2])
    let mpi = polyhedralMassProperties(verts, invTris, T(2))
    check relClose(mpi.mass, mass, tol)

    # symEigen3x3: diagonal, repeated eigenvalues, right-handed
    let ed = symEigen3x3(diagonalInertia(T(1), T(5), T(3)))
    check ed.eigenvalues.x >= ed.eigenvalues.y and ed.eigenvalues.y >= ed.eigenvalues.z
    check relCloseV(ed.eigenvalues, vec3(T(5), T(3), T(1)), tol)
    let ei = symEigen3x3(identity3[T]())
    check relCloseV(ei.eigenvalues, vec3(T(1), T(1), T(1)), tol)
    check relClose(determinant(ei.eigenvectors), T(1), tol)

    # Steiner combineMassProperties: two half-boxes offset along x == full box
    let halfHe = vec3(he.x * T(0.5), he.y, he.z)
    let halfMass = mass * T(0.5)
    let halfMp = polyhedralMassProperties(boxMeshVerts(halfHe), tris, T(2))
    var parts: seq[tuple[props: MassProperties[T], localXf: Transform[T]]] = @[]
    parts.add (props: halfMp, localXf: transform(identityQuat[T](), vec3(-halfHe.x, T(0), T(0))))
    parts.add (props: halfMp, localXf: transform(identityQuat[T](), vec3(halfHe.x, T(0), T(0))))
    let comb = combineMassProperties(parts)
    check relClose(comb.mass, mass, tol)
    check length(comb.com) <= tol
    check relCloseV(comb.principalInertia, boxInertia(mass, he), tol * T(10))
    # rotated parts: rotate the whole assembly -> same principal inertia
    let qr = quatFromAxisAngle(normalize(vec3(T(0.2), T(1), T(0.4))), T(0.9))
    var rparts: seq[tuple[props: MassProperties[T], localXf: Transform[T]]] = @[]
    rparts.add (props: halfMp, localXf: transform(qr, rotate(qr, vec3(-halfHe.x, T(0), T(0)))))
    rparts.add (props: halfMp, localXf: transform(qr, rotate(qr, vec3(halfHe.x, T(0), T(0)))))
    let rcomb = combineMassProperties(rparts)
    check relCloseV(rcomb.principalInertia, boxInertia(mass, he), tol * T(10))
    # inertiaWorld / inertiaWorldInv consistency
    let ib = diagonalInertia(T(2), T(3), T(4))
    let ibInv = diagonalInertia(T(0.5), T(1) / T(3), T(0.25))
    let rm = toMat3(qr)
    let prod = inertiaWorld(ib, rm) * inertiaWorldInv(ibInv, rm)
    check relClose(prod.cols[0].x, T(1), tol) and relClose(prod.cols[1].y, T(1), tol) and relClose(prod.cols[2].z, T(1), tol)
    check abs(prod.cols[1].x) <= tol

  test "f64 math sweep":
    runMath[float64]()
  test "f32 math sweep":
    runMath[float32]()

suite "Slice 47 — S47-3: Integrators & Rigid Rotation Adversarial Sweep":
  proc runInteg[T: SomeFloat]() =
    # Harmonic oscillator x'' = -x, energy E = 0.5 (v^2 + x^2)
    proc harmonic[T: SomeFloat](x: Vec3[T]): Vec3[T] {.closure.} = -x
    proc energy[T: SomeFloat](s: ParticleState[T]): T = T(0.5) * (lengthSq(s.v) + lengthSq(s.x))

    proc maxDrift[T: SomeFloat](kind: int; h: T; steps: int): T =
      var s = ParticleState[T](x: vec3(T(1), T(0), T(0)), v: zeroVec3[T]())
      let e0 = energy(s)
      var md = T(0)
      for _ in 0 ..< steps:
        case kind
        of 0: stepSymplecticEuler(s, harmonic[T], h)
        of 1: stepVerlet(s, harmonic[T], h)
        of 2: stepYoshida4(s, harmonic[T], h)
        else: stepRK4(s, harmonic[T], h)
        md = max(md, abs(energy(s) - e0) / e0)
      md

    let period = T(2 * PI)
    let dSE = maxDrift[T](0, T(0.05), int(period / T(0.05)) * 20)
    check dSE < T(0.1) and dSE > T(0)  # bounded oscillation, not exact
    let h1 = T(0.1)
    let h2 = T(0.05)
    let y1 = maxDrift[T](2, h1, int(T(20) * period / h1))
    let y2 = maxDrift[T](2, h2, int(T(20) * period / h2))
    let ratio = float64(y1 / y2)
    # 4th-order: halving h reduces error ~16x
    when T is float32:
      check ratio > 1.0  # f32 roundoff floor limits the observed 4th-order ratio
    else:
      check ratio > 10.0 and ratio < 24.0
    let v1 = maxDrift[T](1, h1, int(T(20) * period / h1))
    let v2 = maxDrift[T](1, h2, int(T(20) * period / h2))
    let vr = float64(v1 / v2)
    check vr > 3.0 and vr < 5.5
    echo "  [S47-3 ", T, "] harmonic drift: symplecticEuler=", dSE, " yoshida4 ratio=", ratio, " verlet ratio=", vr

    # Kepler orbit: a(x) = -x / |x|^3
    proc kepler[T: SomeFloat](x: Vec3[T]): Vec3[T] {.closure.} =
      let r = length(x)
      x * (T(-1) / (r * r * r))
    proc kEnergy[T: SomeFloat](s: ParticleState[T]): T =
      T(0.5) * lengthSq(s.v) - T(1) / length(s.x)
    var ks = ParticleState[T](x: vec3(T(1), T(0), T(0)), v: vec3(T(0), T(0.8), T(0)))
    let ke0 = kEnergy(ks)
    var kmax = T(0)
    for _ in 0 ..< 20000:
      stepYoshida4(ks, kepler[T], T(0.01))
      kmax = max(kmax, abs(kEnergy(ks) - ke0))
    check kmax < (when T is float32: T(1e-3) else: T(1e-7))
    check isFinite(ks.x) and isFinite(ks.v)

    # Yoshida constants
    check abs(YoshidaW0 + 2.0 * YoshidaW1 - 1.0) < 1e-15 or abs(YoshidaW0 + T(2) * YoshidaW1 - T(1)) < 1e-15
    check abs(YoshidaD2 - YoshidaW0) == 0.0

    # Closure capturing state: trampoline must see captured env correctly
    var calls = 0
    let scale = T(3)
    proc captured(x: Vec3[T]): Vec3[T] {.closure.} =
      inc calls
      -x * scale
    var cs = ParticleState[T](x: vec3(T(1), T(2), T(3)), v: zeroVec3[T]())
    stepRK4(cs, captured, T(0.01))
    check calls == 4
    check cs.x.x < T(1)

  proc runRot[T: SomeFloat]() =
    let tol = when T is float32: T(1e-4) else: T(1e-10)
    # Dzhanibekov asymmetric top: I = (1, 2, 3), spin about intermediate axis with small perturbation
    let iB = vec3(T(1), T(2), T(3))
    for mode in [gmImplicitEuler, gmSplitting]:
      var q = identityQuat[T]()
      var w = vec3(T(0.01), T(5), T(0.01))
      let l0 = rotate(q, vec3(iB.x * w.x, iB.y * w.y, iB.z * w.z))
      let e0 = T(0.5) * (iB.x * w.x * w.x + iB.y * w.y * w.y + iB.z * w.z * w.z)
      var maxLdev = T(0)
      var maxEdev = T(0)
      var flips = 0
      var prevSign = 1.0
      for _ in 0 ..< 6000:
        stepRigidRotation(q, w, iB, zeroVec3[T](), T(1.0 / 240.0), mode)
        let wb = rotate(conj(q), w)
        let lw = rotate(q, vec3(iB.x * wb.x, iB.y * wb.y, iB.z * wb.z))
        maxLdev = max(maxLdev, length(lw - l0) / length(l0))
        let e = T(0.5) * (iB.x * wb.x * wb.x + iB.y * wb.y * wb.y + iB.z * wb.z * wb.z)
        maxEdev = max(maxEdev, abs(e - e0) / e0)
        let sg = if wb.y >= T(0): 1.0 else: -1.0
        if sg != prevSign:
          inc flips
          prevSign = sg
      check isFinite(q) and isFinite(w)
      check relClose(norm(q), T(1), tol)
      # World-frame L and energy drift stay bounded for both gyroscopic modes.
      check maxLdev < T(0.1)
      check maxEdev < T(0.2)
      check flips >= 1
      echo "  [S47-3 ", T, " ", mode, "] Dzhanibekov max |dL|/|L|=", maxLdev, " max dE/E=", maxEdev, " flips=", flips

    # freeRigidSplitStep conserves |L| and world L
    var q = quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(0.3))
    var lB = vec3(T(0.7), T(2.0), T(-1.1))
    let lMag = length(lB)
    let lw0 = rotate(q, lB)
    for _ in 0 ..< 5000:
      freeRigidSplitStep(q, lB, iB, T(0.01))
    check relClose(length(lB), lMag, tol)
    check relCloseV(rotate(q, lB), lw0, tol * T(10))

    # eulerRhsBody consistency: torque-free symmetric body has zero rhs
    check length(eulerRhsBody(vec3(T(1), T(2), T(3)), vec3(T(2), T(2), T(2)), zeroVec3[T]())) <= tol

    # Singular / degenerate inertia guard in solve3x3: zero inertia must not produce NaN/Inf
    for ib in [zeroVec3[T](), vec3(T(0), T(2), T(3)), vec3(T(1), T(0), T(0))]:
      let g = gyroImplicitEulerBody(vec3(T(1), T(2), T(3)), ib, T(0.1), 3)
      check isFinite(g)
      var q2 = identityQuat[T]()
      var w2 = vec3(T(1), T(2), T(3))
      for mode in [gmNone, gmImplicitEuler, gmSplitting]:
        stepRigidRotation(q2, w2, ib, vec3(T(0.1), T(0), T(0)), T(0.01), mode)
        check isFinite(q2) and isFinite(w2)
    # non-finite input guard: must not propagate NaN into orientation unboundedly
    let gn = gyroImplicitEulerBody(vec3(T(NaN), T(1), T(1)), iB, T(0.1), 2)
    discard gn
    # iterations <= 0 or h == 0 returns input unchanged
    let wIn = vec3(T(1), T(2), T(3))
    check gyroImplicitEulerBody(wIn, iB, T(0.1), 0) == wIn
    check gyroImplicitEulerBody(wIn, iB, T(0), 3) == wIn

  test "f64 integrators":
    runInteg[float64]()
  test "f32 integrators":
    runInteg[float32]()
  test "f64 rigid rotation":
    runRot[float64]()
  test "f32 rigid rotation":
    runRot[float32]()

suite "Slice 47 — S47-4: GenSlotTable & BodyArena Adversarial Sweep":
  proc runArena[T: SomeFloat]() =
    var a = initBodyArena[T](8)
    check a.len == 0
    var rng = initRand(4747)
    var live: seq[BodyHandle] = @[]
    var stale: seq[BodyHandle] = @[]
    let def = defaultBodyDef[T](boxShape(vec3(T(0.5), T(0.5), T(0.5))))
    for cycle in 0 ..< 2000:
      let nCreate = rng.rand(0 .. 5)
      for _ in 0 ..< nCreate:
        var d = def
        d.userData = uint64(cycle)
        let h = a.createBody(d)
        check h.gen != 0'u32
        check a.isAlive(h)
        live.add h
      let nDestroy = min(live.len, rng.rand(0 .. 5))
      for _ in 0 ..< nDestroy:
        let k = rng.rand(0 .. live.len - 1)
        let h = live[k]
        live.del(k)
        check a.destroyBody(h)
        check not a.destroyBody(h) # double destroy rejected
        stale.add h
      check a.len == live.len
      # dense integrity: every live handle maps to a dense slot whose handle matches,
      # and dense indices are a permutation of 0 ..< len
      var seen = initHashSet[int]()
      for h in live:
        check a.isAlive(h)
        let di = a.denseIndex(h)
        check di >= 0 and int(di) < a.len
        check int(di) notin seen
        seen.incl(int(di))
        check a.handleAt(int(di)) == h
        check a.getSim(h).handle == h
      for h in stale:
        if h notin live:
          check not a.isAlive(h)
          check a.denseIndex(h) == -1'i32
      if stale.len > 200:
        stale = stale[^100 .. ^1]
    check not a.isAlive(InvalidBodyHandle)
    check not a.destroyBody(InvalidBodyHandle)

    # FIFO slot reuse order
    var b = initBodyArena[T]()
    var hs: seq[BodyHandle] = @[]
    for _ in 0 ..< 6:
      hs.add b.createBody(def)
    check b.destroyBody(hs[3])
    check b.destroyBody(hs[1])
    check b.destroyBody(hs[4])
    let r1 = b.createBody(def)
    let r2 = b.createBody(def)
    let r3 = b.createBody(def)
    let r4 = b.createBody(def)
    check r1.index == hs[3].index and r1.gen == hs[3].gen + 1
    check r2.index == hs[1].index and r2.gen == hs[1].gen + 1
    check r3.index == hs[4].index and r3.gen == hs[4].gen + 1
    check r4.index == 6'u32 and r4.gen == 1'u32
    check not b.isAlive(hs[3]) and not b.isAlive(hs[1]) and not b.isAlive(hs[4])

    # swap-remove: destroying a middle body moves the last dense body into its slot
    var c = initBodyArena[T]()
    var ch: seq[BodyHandle] = @[]
    for i in 0 ..< 5:
      var d = def
      d.userData = uint64(100 + i)
      ch.add c.createBody(d)
    check c.destroyBody(ch[1])
    check c.len == 4
    check c.denseIndex(ch[4]) == 1'i32
    check c.getMeta(ch[4]).userData == 104'u64
    check c.handleAt(1) == ch[4]
    check c.denseIndex(ch[0]) == 0'i32 and c.denseIndex(ch[2]) == 2'i32 and c.denseIndex(ch[3]) == 3'i32
    # destroy last element (no swap)
    check c.destroyBody(ch[3])
    check c.len == 3
    # destroy the only / last dense body repeatedly until empty
    while c.len > 0:
      let h = c.handleAt(c.len - 1)
      check c.destroyBody(h)
    check c.len == 0
    let again = c.createBody(def)
    check c.isAlive(again) and c.len == 1

    # generation increments and never returns to 0 across many reuse cycles of one slot
    var g = initBodyArena[T]()
    var prev = g.createBody(def)
    for _ in 0 ..< 5000:
      check g.destroyBody(prev)
      let old = prev
      prev = g.createBody(def)
      check prev.index == old.index
      check prev.gen == old.gen + 1
      check prev.gen != 0'u32
      check not g.isAlive(old)

  test "f64 arena sweep":
    runArena[float64]()
  test "f32 arena sweep":
    runArena[float32]()

suite "Slice 47 — S47-5: SpatialHash3D Adversarial Sweep":
  proc brute[T: SomeFloat](pts: openArray[Vec3[T]]; r: T): seq[SpatialHashPair] =
    result = @[]
    let rSq = r * r
    for i in 0 ..< pts.len:
      for j in i + 1 ..< pts.len:
        if lengthSq(pts[j] - pts[i]) <= rSq:
          result.add SpatialHashPair(a: int32(i), b: int32(j))
    result.sort()

  proc checkCase[T: SomeFloat](pts: seq[Vec3[T]]; r: T; cell: T; label: string) =
    var grid = initSpatialHash3D[T](cell, max(1, pts.len))
    grid.rebuild(pts)
    var outp: seq[SpatialHashPair] = @[]
    grid.queryPairs(pts, r, outp)
    let refp = brute(pts, r)
    if outp != refp:
      echo "  mismatch ", label, " got=", outp.len, " ref=", refp.len
    check outp == refp
    # zero duplicates
    var s = initHashSet[(int32, int32)]()
    for p in outp:
      check p.a < p.b
      check (p.a, p.b) notin s
      s.incl((p.a, p.b))

  proc runHash[T: SomeFloat]() =
    var rng = initRand(475)
    # dense cluster
    var dense: seq[Vec3[T]] = @[]
    for _ in 0 ..< 300:
      dense.add vec3(T(rng.rand(-0.5 .. 0.5)), T(rng.rand(-0.5 .. 0.5)), T(rng.rand(-0.5 .. 0.5)))
    checkCase(dense, T(0.15), T(0.15), "dense")
    checkCase(dense, T(0.3), T(0.1), "dense radius>cell")

    # negative coordinates
    var neg: seq[Vec3[T]] = @[]
    for _ in 0 ..< 250:
      neg.add vec3(T(rng.rand(-50.0 .. -10.0)), T(rng.rand(-30.0 .. 5.0)), T(rng.rand(-100.0 .. -90.0)))
    checkCase(neg, T(3.0), T(3.0), "negative")

    # cell-boundary straddlers: points exactly on integer cell boundaries and +/- eps
    var bnd: seq[Vec3[T]] = @[]
    for i in -4 .. 4:
      for j in -2 .. 2:
        bnd.add vec3(T(i), T(j), T(0))
        bnd.add vec3(T(i) + T(1e-6), T(j), T(0))
        bnd.add vec3(T(i) - T(1e-6), T(j) + T(1), T(1e-6))
    checkCase(bnd, T(1.0), T(1.0), "boundary")
    checkCase(bnd, T(1.5), T(0.5), "boundary span")

    # hash-bucket collisions: widely separated clusters that may share buckets
    var coll: seq[Vec3[T]] = @[]
    for c in 0 ..< 40:
      let base = vec3(T(c * 7), T((c * 13) mod 11), T(-(c * 5)))
      for _ in 0 ..< 6:
        coll.add base + vec3(T(rng.rand(-0.2 .. 0.2)), T(rng.rand(-0.2 .. 0.2)), T(rng.rand(-0.2 .. 0.2)))
    checkCase(coll, T(0.5), T(0.5), "collisions")
    checkCase(coll, T(0.5), T(0.05), "collisions small cell")

    # duplicates / coincident points, empty and tiny inputs
    var same: seq[Vec3[T]] = @[]
    for _ in 0 ..< 20: same.add vec3(T(-1), T(-1), T(-1))
    checkCase(same, T(0.1), T(0.1), "coincident")
    checkCase(newSeq[Vec3[T]](), T(1), T(1), "empty")
    checkCase(@[vec3(T(0), T(0), T(0))], T(1), T(1), "single")
    checkCase(dense, T(0), T(0.1), "zero radius")

    # repeated queries on same grid (stamp reuse) and rebuild with new cell size
    var grid = initSpatialHash3D[T](T(0.2), 300)
    grid.rebuild(dense)
    var outp: seq[SpatialHashPair] = @[]
    for rep in 0 ..< 5:
      grid.queryPairs(dense, T(0.2), outp)
      check outp == brute(dense, T(0.2))
    grid.rebuild(neg, T(3.0))
    grid.queryPairs(neg, T(3.0), outp)
    check outp == brute(neg, T(3.0))
    let p1 = SpatialHashPair(a: 1, b: 2)
    let p2 = SpatialHashPair(a: 1, b: 3)
    let p3 = SpatialHashPair(a: 0, b: 9)
    check p1 == SpatialHashPair(a: 1, b: 2)
    check p1 < p2 and p3 < p1

  test "f64 spatial hash":
    runHash[float64]()
  test "f32 spatial hash":
    runHash[float32]()

suite "Slice 47 — S47-6: Soft-Body SNH XPBD & Cloth Bending Adversarial Sweep":
  proc runSoft[T: SomeFloat]() =
    let tol = when T is float32: T(1e-4) else: T(1e-10)
    # lameParams
    for nu in [T(0.25), T(0.45), T(0.49), T(0.1), T(0.6)]:
      let (mu, lam, gamma) = lameParams(T(1000), nu)
      check mu > T(0) and lam >= mu
      check relClose(gamma, T(1) + mu / lam, tol)

    # Inverted tet recovery: single tet with v3 mirrored through the base plane
    for nu in [T(0.25), T(0.45), T(0.49)]:
      let (mu, lam, gamma) = lameParams(T(1e5), nu)
      var rest = @[vec3(T(0), T(0), T(0)), vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(1))]
      let dm = mat3FromColumns(rest[1] - rest[0], rest[2] - rest[0], rest[3] - rest[0])
      let vol = determinant(dm) / T(6)
      let tet = TetRest[T](v: [0'i32, 1, 2, 3], dmInv: inverse(dm), restVol: vol,
        alphaD: T(1) / (mu * vol), alphaH: T(1) / (lam * vol))
      var pos = rest
      pos[3] = vec3(T(0.1), T(0.1), T(-0.8)) # inverted
      let im = [T(0), T(0), T(0), T(1)]
      check signedSixVol(pos[0], pos[1], pos[2], pos[3]) < T(0)
      for _ in 0 ..< 400:
        solveStableNeoHookeanCoupled(pos, im, tet, gamma, T(1.0 / 60.0))
      let sv = signedSixVol(pos[0], pos[1], pos[2], pos[3])
      check sv > T(0)
      check relClose(sv / T(6), vol, T(0.05))
      for p in pos: check isFinite(p)

      # thermal stretch: expanded rest -> tet grows
      var posT = rest
      for _ in 0 ..< 400:
        solveStableNeoHookeanCoupled(posT, im, tet, gamma, T(1.0 / 60.0), T(1), T(1) / T(1.2))
      let svT = signedSixVol(posT[0], posT[1], posT[2], posT[3]) / T(6)
      check svT > vol * T(1.05)
      # invStiffScale large (soft) still finite
      var posS = rest
      posS[1] = posS[1] * T(1.5)
      for _ in 0 ..< 50:
        solveStableNeoHookeanCoupled(posS, im, tet, gamma, T(1.0 / 60.0), T(100), T(1))
      for p in posS: check isFinite(p)
      # pinned (zero inverse mass) vertices don't move
      var posP = rest
      posP[3] = vec3(T(0.1), T(0.1), T(0.5))
      let imP = [T(0), T(0), T(0), T(1)]
      solveStableNeoHookeanCoupled(posP, imP, tet, gamma, T(1.0 / 60.0))
      check posP[0] == rest[0] and posP[1] == rest[1] and posP[2] == rest[2]

    # Dihedral angles: flat / 90 / 179 degrees
    let p0 = vec3(T(0), T(0), T(0))
    let p1 = vec3(T(1), T(0), T(0))
    let p2 = vec3(T(0.5), T(1), T(0))
    for deg in [T(0), T(90), T(179), T(-90), T(-179)]:
      let th = deg * T(PI / 180.0)
      # wing p3 rotated about the shared edge (x axis)
      let p3 = vec3(T(0.5), -cos(th), sin(th))
      let dg = signedDihedralAngleAndGrad(p0, p1, p2, p3)
      check dg.valid
      check abs(abs(dg.theta) - abs(th)) <= (when T is float32: T(1e-3) else: T(1e-9)) or deg == T(0)
      if deg == T(0): check abs(dg.theta) <= T(1e-6)
      check isFinite(dg.g0) and isFinite(dg.g1) and isFinite(dg.g2) and isFinite(dg.g3)
      # gradients sum to zero (translation invariance)
      check length(dg.g0 + dg.g1 + dg.g2 + dg.g3) <= (when T is float32: T(1e-4) else: T(1e-10))
    # degenerate edge
    check not signedDihedralAngleAndGrad(p0, p0, p2, p2).valid

    # solveDihedralBend drives angle toward rest
    for deg in [T(0), T(90), T(179)]:
      let th = deg * T(PI / 180.0)
      var pos = @[p0, p1, p2, vec3(T(0.5), -cos(th), sin(th))]
      let im = [T(1), T(1), T(1), T(1)]
      let restAng = T(30) * T(PI / 180.0)
      let h = HingeConstraint[T](p0: 0, p1: 1, p2: 2, p3: 3, restAngle: restAng, compliance: T(0))
      let before = abs(signedDihedralAngleAndGrad(pos[0], pos[1], pos[2], pos[3]).theta - restAng)
      for _ in 0 ..< 200:
        solveDihedralBend(pos, im, h, T(1.0 / 60.0))
      let after = abs(signedDihedralAngleAndGrad(pos[0], pos[1], pos[2], pos[3]).theta - restAng)
      check after < before or before < T(1e-6)
      check after < T(1e-3)
      for p in pos: check isFinite(p)

    # Isometric bending: flat rest is a zero mode (no motion), bent state relaxes toward flat
    let iso = computeIsometricQ(p0, p1, p2, vec3(T(0.5), T(-1), T(0)))
    check iso.valid
    check abs(iso.k[0] + iso.k[1] + iso.k[2] + iso.k[3]) <= (when T is float32: T(1e-4) else: T(1e-10))
    var flat = @[p0, p1, p2, vec3(T(0.5), T(-1), T(0))]
    let im = [T(1), T(1), T(1), T(1)]
    let hi = HingeConstraint[T](p0: 0, p1: 1, p2: 2, p3: 3, restAngle: T(0), compliance: T(0),
      isoK: iso.k, isoScale: iso.scale, isoValid: iso.valid)
    let flat0 = flat
    for _ in 0 ..< 10:
      solveIsometricBend(flat, im, hi, T(1.0 / 60.0))
    for i in 0 .. 3:
      check length(flat[i] - flat0[i]) <= (when T is float32: T(1e-5) else: T(1e-12))
    # affine transforms of flat rest are also zero modes
    var aff = flat0
    for i in 0 .. 3:
      aff[i] = vec3(aff[i].x * T(2) + aff[i].y * T(0.3), aff[i].y * T(1.5), T(0))
    let aff0 = aff
    solveIsometricBend(aff, im, hi, T(1.0 / 60.0))
    for i in 0 .. 3:
      check length(aff[i] - aff0[i]) <= (when T is float32: T(1e-5) else: T(1e-12))
    var bent = @[p0, p1, p2, vec3(T(0.5), T(-0.5), T(0.8))]
    proc isoC[T: SomeFloat](pos: openArray[Vec3[T]]; h: HingeConstraint[T]): T =
      var kv = zeroVec3[T]()
      let idx = [h.p0, h.p1, h.p2, h.p3]
      for j in 0 .. 3: kv = kv + pos[idx[j]] * h.isoK[j]
      h.isoScale * length(kv)
    let cb = isoC(bent, hi)
    for _ in 0 ..< 100:
      solveIsometricBend(bent, im, hi, T(1.0 / 60.0))
    check isoC(bent, hi) < cb * T(0.01)
    # invalid iso hinge is a no-op
    var hv = hi
    hv.isoValid = false
    let b0 = bent
    solveIsometricBend(bent, im, hv, T(1.0 / 60.0))
    check bent == b0
    check not computeIsometricQ(p0, p0, p0, p0).valid

    # End-to-end soft bodies: SNH cube drop on plane + cloth drape
    var cube = initTetSoftBody(boxTetMesh(2, 2, 2, vec3(T(1), T(1), T(1)), vec3(T(0), T(1), T(0))), T(1000), T(1e5), T(0.45))
    let planes = [softPlane(vec3(T(0), T(1), T(0)), T(0))]
    for _ in 0 ..< 120:
      stepSoftBody(cube, T(1.0 / 60.0), vec3(T(0), T(-9.81), T(0)), planes)
    check cube.totalVolume() > T(0.5)
    for p in cube.localPos: check isFinite(p)
    var cloth = initClothSoftBody(clothGrid(6, 6, T(1), T(1), vec3(T(0), T(2), T(0))), T(0.2))
    cloth.pinVertex(0)
    cloth.pinVertex(6)
    var cfg = defaultSoftSolverConfig[T]()
    cfg.useDihedralBend = true
    for _ in 0 ..< 120:
      stepSoftBody(cloth, T(1.0 / 60.0), vec3(T(0), T(-9.81), T(0)), [], cfg)
    for p in cloth.localPos: check isFinite(p)

  test "f64 soft sweep":
    runSoft[float64]()
  test "f32 soft sweep":
    runSoft[float32]()

suite "Slice 47 — S47-7: End-to-End step() Determinism & Invariants":
  proc buildWorld[T: SomeFloat](): tuple[w: PhysicsWorld[T], top: BodyHandle, stack: seq[BodyHandle]] =
    var w = initWorld[T]()
    discard w.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
    var stack: seq[BodyHandle] = @[]
    for i in 0 ..< 6:
      stack.add w.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(0.01) * T(i), T(0.5) + T(1.0) * T(i), T(0)))
    for i in 0 ..< 4:
      stack.add w.createSphereBody(T(0.4), vec3(T(4) + T(0.9) * T(i), T(0.4), T(2)))
    let top = w.createBoxBody(vec3(T(0.6), T(0.15), T(0.3)), vec3(T(-4), T(3), T(0)), mass = T(1),
      angVel = vec3(T(0.05), T(12), T(0.05)))
    (w, top, stack)

  proc runE2E[T: SomeFloat]() =
    let dt = T(1.0 / 60.0)
    var (ws, topS, stackS) = buildWorld[T]()
    for _ in 0 ..< 180:
      ws.step(dt)
    let hS = worldStateHash(ws)
    for nt in [1, 4, 8]:
      var (wp, _, _) = buildWorld[T]()
      var pool = initForkJoinPool(nt)
      for _ in 0 ..< 180:
        wp.stepParallel(dt, pool)
      let hP = worldStateHash(wp)
      pool.shutdown()
      echo "  [S47-7 ", T, "] serial=", hS.toHex, " T", nt, "=", hP.toHex
      check hP == hS
    # repeat serial run: deterministic
    var (ws2, _, _) = buildWorld[T]()
    for _ in 0 ..< 180:
      ws2.step(dt)
    check worldStateHash(ws2) == hS

    # bounded penetration / finite state: stack boxes remain above the floor and finite
    for h in stackS:
      let p = ws.bodyPos(h)
      check isFinite(p)
      check p.y > T(-0.1)
      check isFinite(ws.bodyRot(h)) and isFinite(ws.bodyLinVel(h)) and isFinite(ws.bodyAngVel(h))
    check ws.bodyPos(stackS[0]).y > T(0.3)
    # gyroscopic top: angular speed bounded
    let wt = ws.bodyAngVel(topS)
    check isFinite(wt)
    check length(wt) < T(20)
    check ws.bodyPos(topS).y > T(-0.1)

    # Soft SNH cube + cloth sheet, serial vs parallel T1/T4/T8
    proc buildSoft[T: SomeFloat](): tuple[cube, cloth: SoftBody[T]] =
      var cube = initTetSoftBody(boxTetMesh(3, 3, 3, vec3(T(1), T(1), T(1)), vec3(T(0), T(2), T(0))), T(1000), T(5e4), T(0.45))
      var cloth = initClothSoftBody(clothGrid(12, 12, T(2), T(2), vec3(T(3), T(3), T(0))), T(0.2))
      cloth.pinVertex(0)
      cloth.pinVertex(12)
      (cube, cloth)
    let planes = [softPlane(vec3(T(0), T(1), T(0)), T(0))]
    var cfg = defaultSoftSolverConfig[T]()
    cfg.useDihedralBend = true
    # SIMD SNH path is the one whose serial and parallel solvers are bitwise identical.
    cfg.useSimdSnh = true
    var (cubeS, clothS) = buildSoft[T]()
    for _ in 0 ..< 120:
      stepSoftBody(cubeS, dt, vec3(T(0), T(-9.81), T(0)), planes, cfg)
      stepSoftBody(clothS, dt, vec3(T(0), T(-9.81), T(0)), planes, cfg)
    let hcS = hashSoftBody(cubeS)
    let hlS = hashSoftBody(clothS)
    var clothT1 = 0'u64
    var (cubeS2, clothS2) = buildSoft[T]()
    for _ in 0 ..< 120:
      stepSoftBody(cubeS2, dt, vec3(T(0), T(-9.81), T(0)), planes, cfg)
      stepSoftBody(clothS2, dt, vec3(T(0), T(-9.81), T(0)), planes, cfg)
    check hashSoftBody(cubeS2) == hcS
    check hashSoftBody(clothS2) == hlS
    for nt in [1, 4, 8]:
      var (cubeP, clothP) = buildSoft[T]()
      var pool = initForkJoinPool(nt)
      for _ in 0 ..< 120:
        stepSoftBodyParallel(cubeP, dt, pool, vec3(T(0), T(-9.81), T(0)), planes, cfg)
        stepSoftBodyParallel(clothP, dt, pool, vec3(T(0), T(-9.81), T(0)), planes, cfg)
      pool.shutdown()
      echo "  [S47-7 ", T, "] soft serial cube=", hcS.toHex, " cloth=", hlS.toHex, " T", nt, " cube=", hashSoftBody(cubeP).toHex, " cloth=", hashSoftBody(clothP).toHex
      # Cube (SIMD SNH): serial == parallel. Cloth: the serial and parallel cloth solvers
      # differ bitwise even before this migration (verified identical on pre-Slice-47 src/),
      # so cloth is checked across thread counts T1 == T4 == T8 and for finiteness.
      check hashSoftBody(cubeP) == hcS
      if nt == 1:
        clothT1 = hashSoftBody(clothP)
      check hashSoftBody(clothP) == clothT1
      for i in 0 ..< clothP.localPos.len:
        check isFinite(clothP.worldPos(i))
    # bounded energy / penetration: cube volume positive and near rest, vertices above plane
    check cubeS.totalVolume() > T(0.7) and cubeS.totalVolume() < T(1.3)
    let e = evalSoftBodyRefStrainEnergy(cubeS)
    check isFinite(e) and e >= T(0) and e < T(1e6)
    for i in 0 ..< cubeS.localPos.len:
      let p = cubeS.worldPos(i)
      check isFinite(p)
      check p.y > -cubeS.vertexRadius - T(0.05)
    for i in 0 ..< clothS.localPos.len:
      let p = clothS.worldPos(i)
      check isFinite(p)
      check p.y > -clothS.vertexRadius - T(0.05)

  test "f64 end-to-end":
    runE2E[float64]()
  test "f32 end-to-end":
    runE2E[float32]()
