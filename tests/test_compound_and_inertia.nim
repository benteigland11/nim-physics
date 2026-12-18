## Build Slice 11 Unit & Numerical Invariant Suite (CMP-1 .. CMP-10)
## Compound Shapes, Composite Inertia, Kallay Polyhedral Mass & gmSplitting Fix
## Tested across both float32 and float64.

import std/[algorithm, math, strutils]
import ../src/nim_physics

type
  SplitMix64 = object
    state: uint64

func nextU64(rng: var SplitMix64): uint64 =
  rng.state += 0x9e3779b97f4a7c15'u64
  var z = rng.state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func nextF64(rng: var SplitMix64): float64 =
  float64(rng.nextU64() shr 11) * (1.0 / float64(1'u64 shl 53))

func nextRange[T: SomeFloat](rng: var SplitMix64; lo, hi: float64): T =
  T(lo + (hi - lo) * rng.nextF64())

proc makeBoxMesh[T: SomeFloat](hx, hy, hz: T; offset: Vec3[T] = zeroVec3[T]()): tuple[verts: seq[Vec3[T]], tris: seq[array[3, int32]]] =
  let verts = @[
    offset + vec3(-hx, -hy, -hz), # 0
    offset + vec3( hx, -hy, -hz), # 1
    offset + vec3( hx,  hy, -hz), # 2
    offset + vec3(-hx,  hy, -hz), # 3
    offset + vec3(-hx, -hy,  hz), # 4
    offset + vec3( hx, -hy,  hz), # 5
    offset + vec3( hx,  hy,  hz), # 6
    offset + vec3(-hx,  hy,  hz), # 7
  ]
  let tris = @[
    [0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32], # -Z
    [4'i32, 5'i32, 6'i32], [4'i32, 6'i32, 7'i32], # +Z
    [0'i32, 1'i32, 5'i32], [0'i32, 5'i32, 4'i32], # -Y
    [2'i32, 3'i32, 7'i32], [2'i32, 7'i32, 6'i32], # +Y
    [0'i32, 4'i32, 7'i32], [0'i32, 7'i32, 3'i32], # -X
    [1'i32, 2'i32, 6'i32], [1'i32, 6'i32, 5'i32], # +X
  ]
  (verts, tris)

proc makeTableCompound[T: SomeFloat](nLegs: int): CompoundBuildResult[T] =
  ## Builds a symmetric table with a flat top (2.0 x 0.2 x 2.0) and nLegs legs of height 1.0
  ## resting with leg bottoms at authoring y = 0.0 and top surface at y = 1.2.
  var inputs: seq[CompoundChildInput[T]] = @[]
  # Tabletop: center y = 1.1, halfExtents = (1.0, 0.1, 1.0), mass = 4.0
  inputs.add(compoundChildInput(
    boxShape(vec3(T(1.0), T(0.1), T(1.0))),
    transform(identityQuat[T](), vec3(T(0), T(1.1), T(0))),
    mass = T(4.0),
    userData = 100'u32,
  ))
  let legShape = boxShape(vec3(T(0.1), T(0.5), T(0.1)))
  if nLegs == 4:
    let xs = [T(-0.8), T(0.8), T(-0.8), T(0.8)]
    let zs = [T(-0.8), T(-0.8), T(0.8), T(0.8)]
    for i in 0 ..< 4:
      inputs.add(compoundChildInput(
        legShape,
        transform(identityQuat[T](), vec3(xs[i], T(0.5), zs[i])),
        mass = T(1.0),
        userData = uint32(i + 1),
      ))
  else:
    for i in 0 ..< nLegs:
      let ang = T(2.0 * PI) * T(i) / T(nLegs)
      let x = T(0.85) * cos(ang)
      let z = T(0.85) * sin(ang)
      inputs.add(compoundChildInput(
        legShape,
        transform(identityQuat[T](), vec3(x, T(0.5), z)),
        mass = T(0.5),
        userData = uint32(i + 1),
      ))
  buildCompoundShape(inputs, recenterToCom = true)

proc makeFlatTriMeshFloor[T: SomeFloat](halfSize: T; nDiv: int): StaticTriMesh[T] =
  let stride = nDiv + 1
  var verts = newSeq[Vec3[T]](stride * stride)
  let step = (T(2) * halfSize) / T(nDiv)
  for iz in 0 .. nDiv:
    for ix in 0 .. nDiv:
      verts[iz * stride + ix] = vec3(-halfSize + T(ix) * step, T(0), -halfSize + T(iz) * step)
  var tris: seq[array[3, int32]] = @[]
  for iz in 0 ..< nDiv:
    for ix in 0 ..< nDiv:
      let i00 = int32(iz * stride + ix)
      let i10 = int32(iz * stride + ix + 1)
      let i01 = int32((iz + 1) * stride + ix)
      let i11 = int32((iz + 1) * stride + ix + 1)
      # Outward +Y winding: (i00, i01, i10) and (i10, i01, i11)
      tris.add([i00, i01, i10])
      tris.add([i10, i01, i11])
  buildStaticTriMesh(verts, tris)

proc runSuite[T: SomeFloat](precName: string) =
  when sizeof(T) == 4:
    let eigTol = T(1e-5)
    let inertTol = T(1e-5)
    let capTol = T(1e-6)
    let rotTol = T(1e-5)
  else:
    let eigTol = T(1e-13)
    let inertTol = T(1e-12)
    let capTol = T(1e-14)
    let rotTol = T(1e-12)

  var rng = SplitMix64(state: 0xC0FFEE_11'u64)

  # --- CMP-1: Jacobi 3x3 Eigensolver across 1,000 PSD tensors ---
  block cmp1:
    var maxRecon = T(0)
    var maxOrtho = T(0)
    var maxSweeps = 0
    for k in 0 ..< 1000:
      let axis = normalizeSafe(vec3(
        nextRange[T](rng, -1.0, 1.0),
        nextRange[T](rng, -1.0, 1.0),
        nextRange[T](rng, -1.0, 1.0),
      ))
      let ang = nextRange[T](rng, -PI, PI)
      let r = toMat3(quatFromAxisAngle(axis, ang))
      var lam: Vec3[T]
      if k < 100:
        # Degenerate equal eigenvalues
        let v = nextRange[T](rng, 0.1, 10.0)
        lam = vec3(v, v, v)
      elif k < 200:
        # Double-degenerate
        let v = nextRange[T](rng, 0.1, 10.0)
        let w = nextRange[T](rng, 0.1, 10.0)
        lam = vec3(v, v, w)
      elif k < 300:
        # 1e6 anisotropy
        let base = nextRange[T](rng, 1e-3, 1.0)
        lam = vec3(base * T(1e6), base * T(1e3), base)
      else:
        lam = vec3(
          nextRange[T](rng, 0.01, 100.0),
          nextRange[T](rng, 0.01, 100.0),
          nextRange[T](rng, 0.01, 100.0),
        )
      let a = r * diagonalInertia(lam.x, lam.y, lam.z) * transpose(r)
      let eig = symEigen3x3(a)
      let recon = eig.eigenvectors * diagonalInertia(eig.eigenvalues.x, eig.eigenvalues.y, eig.eigenvalues.z) * transpose(eig.eigenvectors)
      let diff = Mat3[T](cols: [
        recon.cols[0] - a.cols[0],
        recon.cols[1] - a.cols[1],
        recon.cols[2] - a.cols[2],
      ])
      let relRecon = frobeniusNorm(diff) / max(frobeniusNorm(a), eps[T]())
      let vtv = transpose(eig.eigenvectors) * eig.eigenvectors
      let id3 = identity3[T]()
      let orthoDiff = Mat3[T](cols: [
        vtv.cols[0] - id3.cols[0],
        vtv.cols[1] - id3.cols[1],
        vtv.cols[2] - id3.cols[2],
      ])
      let orthoErr = frobeniusNorm(orthoDiff)
      let detV = determinant(eig.eigenvectors)
      doAssert detV > T(0.99), "CMP-1 det(V) failed: " & $detV
      doAssert eig.sweeps <= 8, "CMP-1 sweeps > 8: " & $eig.sweeps
      if relRecon > maxRecon: maxRecon = relRecon
      if orthoErr > maxOrtho: maxOrtho = orthoErr
      if eig.sweeps > maxSweeps: maxSweeps = eig.sweeps
    doAssert maxRecon < eigTol, "CMP-1 recon failed: " & $maxRecon
    doAssert maxOrtho < eigTol, "CMP-1 ortho failed: " & $maxOrtho
    echo "[", precName, "] CMP-1 PASS: maxRecon=", formatFloat(float64(maxRecon), ffScientific, 2),
         " maxOrtho=", formatFloat(float64(maxOrtho), ffScientific, 2), " maxSweeps=", maxSweeps

  # --- CMP-2: Exact Primitive & Kallay Polyhedral Inertia ---
  block cmp2:
    # 2a. Capsule exact volume-weighted inertia
    let mCap = T(3.7)
    let hh = T(0.85)
    let r = T(0.25)
    let cIn = capsuleInertia(mCap, hh, r)
    let h = T(2) * hh
    let vc = T(PI) * r * r * h
    let vs = (T(4) / T(3)) * T(PI) * r * r * r
    let mc = mCap * vc / (vc + vs)
    let ms = mCap - mc
    let refIy = T(0.5) * mc * r * r + T(0.4) * ms * r * r
    let refIxz = mc * (h * h / T(12) + T(0.25) * r * r) + ms * (T(0.4) * r * r + hh * hh + T(0.75) * hh * r)
    doAssert abs(cIn.y - refIy) / refIy < capTol, "CMP-2 capsule Iy mismatch"
    doAssert abs(cIn.x - refIxz) / refIxz < capTol, "CMP-2 capsule Ix mismatch"
    doAssert abs(cIn.z - refIxz) / refIxz < capTol, "CMP-2 capsule Iz mismatch"
    # Sphere limit (halfHeight = 0)
    let sphCap = capsuleInertia(mCap, T(0), r)
    let sphRef = sphereInertia(mCap, r)
    doAssert abs(sphCap.x - sphRef) / sphRef < capTol, "CMP-2 capsule sphere limit mismatch"

    # 2b. Kallay on offset box (2 x 4 x 6)
    let (bVerts, bTris) = makeBoxMesh(T(1.0), T(2.0), T(3.0), vec3(T(10.0), T(-5.0), T(7.0)))
    let bProps = polyhedralMassProperties(bVerts, bTris, T(2.5))
    let refMass = T(2.5) * T(2.0 * 4.0 * 6.0)
    let refBoxI = boxInertia(refMass, vec3(T(1.0), T(2.0), T(3.0)))
    doAssert abs(bProps.mass - refMass) / refMass < inertTol, "CMP-2 box mass mismatch"
    doAssert length(bProps.com - vec3(T(10.0), T(-5.0), T(7.0))) < inertTol * T(20), "CMP-2 box COM mismatch"
    doAssert abs(bProps.inertiaAtCom.cols[0].x - refBoxI.x) / refBoxI.x < inertTol, "CMP-2 box Ixx mismatch"
    doAssert abs(bProps.inertiaAtCom.cols[1].y - refBoxI.y) / refBoxI.y < inertTol, "CMP-2 box Iyy mismatch"
    doAssert abs(bProps.inertiaAtCom.cols[2].z - refBoxI.z) / refBoxI.z < inertTol, "CMP-2 box Izz mismatch"

    # 2c. Kallay on regular tetrahedron (edge a = sqrt(8), vertices (+-1,+-1,+-1) even parity)
    let tVerts = @[
      vec3(T(1), T(1), T(1)),
      vec3(T(1), T(-1), T(-1)),
      vec3(T(-1), T(1), T(-1)),
      vec3(T(-1), T(-1), T(1)),
    ]
    # Outward CCW faces
    let tTris = @[
      [0'i32, 2'i32, 1'i32],
      [0'i32, 1'i32, 3'i32],
      [0'i32, 3'i32, 2'i32],
      [1'i32, 2'i32, 3'i32],
    ]
    let tProps = polyhedralMassProperties(tVerts, tTris, T(1.0))
    let refTetVol = T(8.0 / 3.0)
    let refTetI = refTetVol * T(8.0) / T(20.0) # (m * a^2) / 20 with a^2 = 8
    doAssert abs(tProps.mass - refTetVol) / refTetVol < inertTol, "CMP-2 tet vol mismatch"
    doAssert length(tProps.com) < inertTol, "CMP-2 tet COM mismatch"
    doAssert abs(tProps.principalInertia.x - refTetI) / refTetI < inertTol, "CMP-2 tet Ix mismatch"
    doAssert abs(tProps.principalInertia.z - refTetI) / refTetI < inertTol, "CMP-2 tet Iz mismatch"

    # 2d. Kallay on thin 10:1:0.1 slab
    let (sVerts, sTris) = makeBoxMesh(T(5.0), T(0.5), T(0.05))
    let sProps = polyhedralMassProperties(sVerts, sTris, T(1.0))
    let refSlabMass = T(10.0 * 1.0 * 0.1)
    let refSlabI = boxInertia(refSlabMass, vec3(T(5.0), T(0.5), T(0.05)))
    doAssert abs(sProps.mass - refSlabMass) / refSlabMass < inertTol, "CMP-2 slab mass mismatch"
    doAssert abs(sProps.inertiaAtCom.cols[0].x - refSlabI.x) / refSlabI.x < inertTol, "CMP-2 slab Ix mismatch"
    doAssert abs(sProps.inertiaAtCom.cols[1].y - refSlabI.y) / refSlabI.y < inertTol, "CMP-2 slab Iy mismatch"
    doAssert abs(sProps.inertiaAtCom.cols[2].z - refSlabI.z) / refSlabI.z < inertTol, "CMP-2 slab Iz mismatch"

    # 2e. ConvexHull with hullTris vs point-cloud tight AABB
    let hullWithTris = convexHullShape(sVerts, sTris)
    let hullNoTris = convexHullShape(sVerts)
    let mpWith = primitiveMassProperties(hullWithTris, refSlabMass)
    let mpNo = primitiveMassProperties(hullNoTris, refSlabMass)
    doAssert abs(mpWith.principalInertia.z - refSlabI.x) / refSlabI.x < inertTol
    doAssert abs(mpNo.principalInertia.x - refSlabI.x) / refSlabI.x < inertTol
    echo "[", precName, "] CMP-2 PASS: capsule, box, regular tet, 10:1:0.1 slab & hullTris exact"

  # --- CMP-3: Steiner Composite Inertia & Rotational Invariance ---
  block cmp3:
    # 8 octant sub-cubes of halfExtent 0.5 assembled into a single cube of halfExtent 1.0
    var octInputs: seq[CompoundChildInput[T]] = @[]
    let subShape = boxShape(vec3(T(0.5), T(0.5), T(0.5)))
    for sx in [-1, 1]:
      for sy in [-1, 1]:
        for sz in [-1, 1]:
          octInputs.add(compoundChildInput(
            subShape,
            transform(identityQuat[T](), vec3(T(sx) * T(0.5), T(sy) * T(0.5), T(sz) * T(0.5))),
            mass = T(1.0),
          ))
    let builtOct = buildCompoundShape(octInputs)
    let refCubeI = boxInertia(T(8.0), vec3(T(1.0), T(1.0), T(1.0)))
    doAssert abs(builtOct.massProps.mass - T(8.0)) < eigTol
    doAssert length(builtOct.massProps.com) < eigTol
    doAssert abs(builtOct.massProps.principalInertia.x - refCubeI.x) / refCubeI.x < eigTol
    doAssert abs(builtOct.massProps.principalInertia.y - refCubeI.y) / refCubeI.y < eigTol
    doAssert abs(builtOct.massProps.principalInertia.z - refCubeI.z) / refCubeI.z < eigTol

    # Asymmetric compound rotational invariance under arbitrary Q
    let asymInputs = @[
      compoundChildInput(boxShape(vec3(T(1.2), T(0.3), T(0.2))), transform(identityQuat[T](), vec3(T(0.4), T(0.1), T(-0.2))), T(2.5)),
      compoundChildInput(sphereShape(T(0.4)), transform(identityQuat[T](), vec3(T(-0.7), T(0.8), T(0.3))), T(1.7)),
      compoundChildInput(capsuleShape(T(0.6), T(0.2)), transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(0.7)), vec3(T(0.2), T(-0.5), T(0.9))), T(3.1)),
    ]
    let b0 = buildCompoundShape(asymInputs)
    let qRot = quatFromAxisAngle(normalizeSafe(vec3(T(0.3), T(-0.7), T(0.6))), T(1.234))
    let rotXf = transform(qRot, zeroVec3[T]())
    var rotInputs = asymInputs
    for i in 0 ..< rotInputs.len:
      rotInputs[i].localXf = rotXf * asymInputs[i].localXf
    let b1 = buildCompoundShape(rotInputs)
    doAssert abs(b1.massProps.principalInertia.x - b0.massProps.principalInertia.x) / b0.massProps.principalInertia.x < rotTol
    doAssert abs(b1.massProps.principalInertia.y - b0.massProps.principalInertia.y) / b0.massProps.principalInertia.y < rotTol
    doAssert abs(b1.massProps.principalInertia.z - b0.massProps.principalInertia.z) / b0.massProps.principalInertia.z < rotTol
    doAssert length(b1.massProps.com - rotate(qRot, b0.massProps.com)) < rotTol * T(10)
    echo "[", precName, "] CMP-3 PASS: 8-octant Steiner & arbitrary-Q rotational invariance"

  # --- CMP-4: Compound BVH Exactness (N = 4, 8, 16, 64) ---
  block cmp4:
    for n in [4, 8, 16, 64]:
      var inputs: seq[CompoundChildInput[T]] = @[]
      for i in 0 ..< n:
        let pos = vec3(
          nextRange[T](rng, -5.0, 5.0),
          nextRange[T](rng, -5.0, 5.0),
          nextRange[T](rng, -5.0, 5.0),
        )
        let he = vec3(
          nextRange[T](rng, 0.2, 0.8),
          nextRange[T](rng, 0.2, 0.8),
          nextRange[T](rng, 0.2, 0.8),
        )
        inputs.add(compoundChildInput(boxShape(he), transform(identityQuat[T](), pos), T(1.0)))
      let built = buildCompoundShape(inputs, recenterToCom = true)
      let cmp = built.compound
      let cmpXf = transform(quatFromAxisAngle(normalizeSafe(vec3(T(1), T(2), T(3))), T(0.5)), vec3(T(1.5), T(-0.5), T(2.0)))

      # 500 random AABB queries
      var bvhOut: array[MaxCandidateChildren, int32]
      for _ in 0 ..< 500:
        let c = vec3(nextRange[T](rng, -6.0, 6.0), nextRange[T](rng, -6.0, 6.0), nextRange[T](rng, -6.0, 6.0))
        let e = vec3(nextRange[T](rng, 0.2, 2.5), nextRange[T](rng, 0.2, 2.5), nextRange[T](rng, 0.2, 2.5))
        let q = aabb(c - e, c + e)
        let nb = queryCompoundAabbInto(cmp, q, bvhOut)
        var bvhSet = newSeq[int32](nb)
        for i in 0 ..< nb: bvhSet[i] = bvhOut[i]
        bvhSet.sort()

        var refSet: seq[int32] = @[]
        for i in 0 ..< n:
          if overlaps(cmp.children[i].localAabb, q):
            refSet.add(int32(i))
        doAssert bvhSet == refSet, "CMP-4 AABB mismatch for N=" & $n

      # 500 random raycast queries
      for _ in 0 ..< 500:
        let orig = vec3(nextRange[T](rng, -10.0, 10.0), nextRange[T](rng, -10.0, 10.0), nextRange[T](rng, -10.0, 10.0))
        let tgt = vec3(nextRange[T](rng, -3.0, 3.0), nextRange[T](rng, -3.0, 3.0), nextRange[T](rng, -3.0, 3.0))
        let dir = tgt - orig
        let hBvh = raycastCompound(cmp, cmpXf, orig, dir, T(2.0))
        var hRef = CompoundRayHit[T](hit: false, subShapeIdx: -1'i32, fraction: T(2.0))
        for i in 0 ..< n:
          let h = raycastShape(orig, dir, cmp.children[i].shape, cmpXf * cmp.children[i].localXf, hRef.fraction)
          if h.hit and h.fraction < hRef.fraction:
            hRef = CompoundRayHit[T](hit: true, subShapeIdx: int32(i), fraction: h.fraction, point: h.point, normal: h.normal)
        doAssert hBvh.hit == hRef.hit, "CMP-4 raycast hit mismatch for N=" & $n
        if hBvh.hit:
          doAssert abs(hBvh.fraction - hRef.fraction) <= T(1e-5), "CMP-4 raycast fraction mismatch"
    echo "[", precName, "] CMP-4 PASS: BVH AABB & raycast 100% exact across N=4,8,16,64 (500 queries each)"

  # --- CMP-5: 4-Leg & 8-Leg Table Multi-Leg Stability ---
  block cmp5:
    for nLegs in [4, 8]:
      var cfg = defaultSolverConfig[T]()
      cfg.enableSleeping = false
      cfg.substeps = 4
      var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
      discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(20), T(1), T(20))), btStatic, pos = vec3(T(0), T(-1), T(0))))
      let table = makeTableCompound[T](nLegs)
      let hTable = w.createCompoundBody(table, btDynamic, authoringPos = vec3(T(0), T(0.05), T(0)), friction = T(0.6))
      let dt = T(1.0 / 60.0)
      var warmHits = 0
      var warmTotal = 0
      var prevFids: seq[uint64] = @[]
      for step in 0 ..< 300:
        w.step(dt)
        var curFids: seq[uint64] = @[]
        for c in w.cache.prev:
          for pi in 0 ..< c.manifold.count:
            let fid = c.manifold.points[pi].featureId
            curFids.add(fid)
            if step >= 100:
              inc warmTotal
              if fid in prevFids:
                inc warmHits
        prevFids = curFids
      let idx = int(w.arena.denseIndex(hTable))
      let expectedComY = table.massProps.com.y
      let yErr = abs(w.arena.sims[idx].pos.y - expectedComY)
      # Compute tilt angle of tabletop up vector relative to world +Y
      let authRot = w.arena.sims[idx].rot * conj(table.massProps.principalRot)
      let upW = rotate(authRot, vec3(T(0), T(1), T(0)))
      let tiltDeg = float64(arccos(clamp(upW.y, T(-1), T(1)))) * (180.0 / PI)
      let speed = float64(length(w.arena.states[idx].linVel))
      let hitRate = if warmTotal > 0: float64(warmHits) / float64(warmTotal) else: 0.0
      doAssert float64(yErr) < 1e-3, "CMP-5 height err: " & $yErr
      doAssert tiltDeg < 0.05, "CMP-5 tilt deg: " & $tiltDeg
      doAssert speed < 1e-3, "CMP-5 speed: " & $speed
      if nLegs == 4:
        doAssert hitRate > 0.80, "CMP-5 4-leg warm-start hit rate too low: " & $hitRate
      echo "[", precName, "] CMP-5 (", nLegs, "-leg) PASS: yErr=", formatFloat(float64(yErr), ffScientific, 2),
           " tiltDeg=", formatFloat(tiltDeg, ffDecimal, 4), " speed=", formatFloat(speed, ffScientific, 2),
           " warmHit=", formatFloat(hitRate * 100.0, ffDecimal, 1), "%"

  # --- CMP-6: L-Bracket Floor+Wall Corner (Multi-Normal Clustering) ---
  block cmp6:
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.substeps = 4
    var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
    # Floor at y = 0, wall at x = -2.0
    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(20), T(1), T(20))), btStatic, pos = vec3(T(0), T(-1), T(0))))
    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(1), T(10), T(20))), btStatic, pos = vec3(T(-3), T(5), T(0))))
    # Also test direct narrowphase multi-normal clustering against a static compound floor+wall
    let cornerInputs = @[
      compoundChildInput(boxShape(vec3(T(20), T(1), T(20))), transform(identityQuat[T](), vec3(T(0), T(-1), T(0))), T(0)),
      compoundChildInput(boxShape(vec3(T(1), T(10), T(20))), transform(identityQuat[T](), vec3(T(-3), T(5), T(0))), T(0)),
    ]
    let cornerBuilt = buildCompoundShape(cornerInputs, recenterToCom = false)
    let lInputs = @[
      compoundChildInput(boxShape(vec3(T(0.5), T(0.1), T(0.4))), transform(identityQuat[T](), vec3(T(0.5), T(0.1), T(0))), T(1.0)),
      compoundChildInput(boxShape(vec3(T(0.1), T(0.5), T(0.4))), transform(identityQuat[T](), vec3(T(0.1), T(0.5), T(0))), T(1.0)),
    ]
    let lBuilt = buildCompoundShape(lInputs, recenterToCom = true)
    # Check multi-normal clustering on direct compound-vs-compound corner contact
    var testMs: array[MaxPairManifolds, ContactManifold[T]]
    let cornerPos = compoundWorldTransform(transform(identityQuat[T](), vec3(T(-2.005), T(-0.005), T(0))), lBuilt.massProps)
    let nM = collideCompoundVsCompound(cornerBuilt.compound, identityTransform[T](), lBuilt.compound, cornerPos, T(0.02), testMs)
    doAssert nM >= 2, "CMP-6 expected >= 2 normal clusters at floor+wall corner, got " & $nM

    let hL = w.createCompoundBody(
      lBuilt, btDynamic,
      authoringPos = vec3(T(-1.95), T(0.05), T(0)),
      linVel = vec3(T(-1.5), T(0), T(0)),
      friction = T(0.5),
    )
    let dt = T(1.0 / 60.0)
    var xMin = T(1e9)
    var yMin = T(1e9)
    for _ in 0 ..< 240:
      w.step(dt)
      let idx = int(w.arena.denseIndex(hL))
      let ab = w.computeBodyAabb(idx)
      if ab.min.x < xMin: xMin = ab.min.x
      if ab.min.y < yMin: yMin = ab.min.y
    let idx = int(w.arena.denseIndex(hL))
    let speed = float64(length(w.arena.states[idx].linVel))
    doAssert float64(xMin) > -2.01, "CMP-6 wall tunneling: xMin=" & $xMin
    doAssert float64(yMin) > -0.01, "CMP-6 floor tunneling: yMin=" & $yMin
    doAssert speed < 1e-3, "CMP-6 did not settle: speed=" & $speed
    echo "[", precName, "] CMP-6 PASS: cornerClusters=", nM, " xMin=", formatFloat(float64(xMin), ffDecimal, 4),
         " yMin=", formatFloat(float64(yMin), ffDecimal, 4), " speed=", formatFloat(speed, ffScientific, 2)

  # --- CMP-7: Compound vs Compound 2-Table Dynamic Stack ---
  block cmp7:
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.substeps = 4
    var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(20), T(1), T(20))), btStatic, pos = vec3(T(0), T(-1), T(0))))
    let table = makeTableCompound[T](4)
    let hBot = w.createCompoundBody(table, btDynamic, authoringPos = vec3(T(0), T(0.01), T(0)), friction = T(0.6))
    let hTop = w.createCompoundBody(table, btDynamic, authoringPos = vec3(T(0), T(1.22), T(0)), friction = T(0.6))
    let dt = T(1.0 / 60.0)
    for _ in 0 ..< 300:
      w.step(dt)
    let iBot = int(w.arena.denseIndex(hBot))
    let iTop = int(w.arena.denseIndex(hTop))
    let authRotTop = w.arena.sims[iTop].rot * conj(table.massProps.principalRot)
    let upTop = rotate(authRotTop, vec3(T(0), T(1), T(0)))
    let tiltDeg = float64(arccos(clamp(upTop.y, T(-1), T(1)))) * (180.0 / PI)
    let speedTop = float64(length(w.arena.states[iTop].linVel))
    let yDiff = abs(w.arena.sims[iTop].pos.y - (w.arena.sims[iBot].pos.y + T(1.2)))
    doAssert tiltDeg < 0.1, "CMP-7 top table tilt: " & $tiltDeg
    doAssert speedTop < 1e-3, "CMP-7 top table speed: " & $speedTop
    doAssert float64(yDiff) < 5e-3, "CMP-7 stack height err: " & $yDiff
    echo "[", precName, "] CMP-7 PASS: 2-table stack tiltDeg=", formatFloat(tiltDeg, ffDecimal, 4),
         " speed=", formatFloat(speedTop, ffScientific, 2), " yDiff=", formatFloat(float64(yDiff), ffScientific, 2)

  # --- CMP-8: Compound vs StaticTriMesh & HeightField (both creation orders) ---
  block cmp8:
    let table = makeTableCompound[T](4)
    let dt = T(1.0 / 60.0)
    for order in 0 .. 1:
      # TriMesh
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.enableSleeping = false
        cfg.substeps = 4
        var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
        let mesh = makeFlatTriMeshFloor[T](T(10.0), 8)
        var hT: BodyHandle
        if order == 0:
          discard w.createStaticTriMeshBody(mesh)
          hT = w.createCompoundBody(table, btDynamic, authoringPos = vec3(T(0), T(0.05), T(0)), friction = T(0.6))
        else:
          hT = w.createCompoundBody(table, btDynamic, authoringPos = vec3(T(0), T(0.05), T(0)), friction = T(0.6))
          discard w.createStaticTriMeshBody(mesh)
        for _ in 0 ..< 240:
          w.step(dt)
        let idx = int(w.arena.denseIndex(hT))
        let ab = w.computeBodyAabb(idx)
        let authRot = w.arena.sims[idx].rot * conj(table.massProps.principalRot)
        let upW = rotate(authRot, vec3(T(0), T(1), T(0)))
        let tiltDeg = float64(arccos(clamp(upW.y, T(-1), T(1)))) * (180.0 / PI)
        doAssert float64(ab.min.y) > -1e-3, "CMP-8 TriMesh order=" & $order & " pen=" & $ab.min.y
        doAssert tiltDeg < 0.1, "CMP-8 TriMesh order=" & $order & " tilt=" & $tiltDeg

      # HeightField
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.enableSleeping = false
        cfg.substeps = 4
        var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
        let heights = newSeq[T](9 * 9) # flat y = 0
        let hf = initHeightField(9, 9, T(2.0), T(2.0), heights, vec3(T(-8), T(0), T(-8)))
        var hT: BodyHandle
        if order == 0:
          discard w.createHeightFieldBody(hf)
          hT = w.createCompoundBody(table, btDynamic, authoringPos = vec3(T(0), T(0.05), T(0)), friction = T(0.6))
        else:
          hT = w.createCompoundBody(table, btDynamic, authoringPos = vec3(T(0), T(0.05), T(0)), friction = T(0.6))
          discard w.createHeightFieldBody(hf)
        for _ in 0 ..< 240:
          w.step(dt)
        let idx = int(w.arena.denseIndex(hT))
        let ab = w.computeBodyAabb(idx)
        let authRot = w.arena.sims[idx].rot * conj(table.massProps.principalRot)
        let upW = rotate(authRot, vec3(T(0), T(1), T(0)))
        let tiltDeg = float64(arccos(clamp(upW.y, T(-1), T(1)))) * (180.0 / PI)
        doAssert float64(ab.min.y) > -1e-3, "CMP-8 HeightField order=" & $order & " pen=" & $ab.min.y
        doAssert tiltDeg < 0.1, "CMP-8 HeightField order=" & $order & " tilt=" & $tiltDeg
    echo "[", precName, "] CMP-8 PASS: Compound vs TriMesh & HeightField (both body orders)"

  # --- CMP-9: gmSplitting Fix A Energy & Angular Momentum (float64) ---
  when sizeof(T) == 8:
    block cmp9:
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.enableSleeping = false
      cfg.gyroMode = gmSplitting
      cfg.substeps = 4
      var w = initWorld[T](cfg = cfg, initialBodyCap = 4)

      # Anisotropic torque-free compound (asymmetric L-shape)
      let lInputs = @[
        compoundChildInput(boxShape(vec3(T(1.5), T(0.2), T(0.15))), transform(identityQuat[T](), vec3(T(0.5), T(0), T(0))), T(2.0)),
        compoundChildInput(boxShape(vec3(T(0.2), T(0.8), T(0.15))), transform(identityQuat[T](), vec3(T(-0.3), T(0.4), T(0.1))), T(1.5)),
      ]
      let built = buildCompoundShape(lInputs, recenterToCom = true)
      let hBody = w.createCompoundBody(
        built, btDynamic,
        angVel = vec3(T(1.0), T(2.0), T(-1.2)),
      )
      let idx = int(w.arena.denseIndex(hBody))
      let iBody = built.massProps.principalInertia

      proc calcTL(w: PhysicsWorld[T]; idx: int; iBody: Vec3[T]): tuple[ke: T, L: Vec3[T]] =
        let q = w.arena.sims[idx].rot
        let wB = rotate(conj(q), w.arena.states[idx].angVel)
        let lB = vec3(iBody.x * wB.x, iBody.y * wB.y, iBody.z * wB.z)
        let ke = T(0.5) * dot(wB, lB)
        (ke, rotate(q, lB))

      let (ke0, l0) = calcTL(w, idx, iBody)
      let l0Mag = length(l0)
      var maxRelT = T(0)
      var maxRelL = T(0)
      let dt = T(1.0 / 60.0)
      for _ in 0 ..< 600:
        w.step(dt)
        let (ke, lW) = calcTL(w, idx, iBody)
        let rT = abs(ke - ke0) / ke0
        let rL = length(lW - l0) / l0Mag
        if rT > maxRelT: maxRelT = rT
        if rL > maxRelL: maxRelL = rL
      doAssert maxRelT < T(1e-4), "CMP-9 gmSplitting energy drift too high: " & $maxRelT
      doAssert maxRelL < T(2e-2), "CMP-9 gmSplitting angular momentum drift too high: " & $maxRelL
      echo "[", precName, "] CMP-9 PASS: gmSplitting maxRelT=", formatFloat(float64(maxRelT), ffScientific, 2),
           " maxRelL=", formatFloat(float64(maxRelL), ffScientific, 2)

  # --- CMP-10: Raycast/Sweep subShapeIdx & Parallel Determinism (T=1..8) ---
  block cmp10:
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    var w = initWorld[T](cfg = cfg, initialBodyCap = 16)
    let table = makeTableCompound[T](4)
    let hTable = w.createCompoundBody(table, btStatic, authoringPos = vec3(T(0), T(0), T(0)))

    # Raycast down onto tabletop (child 0)
    let rTop = w.raycast(vec3(T(0), T(3.0), T(0)), vec3(T(0), T(-5.0), T(0)))
    doAssert rTop.hit and rTop.body == hTable and rTop.subShapeIdx == 0'i32,
      "CMP-10 raycast tabletop subShapeIdx=" & $rTop.subShapeIdx

    # Raycast horizontally into leg 2 (-0.8, 0.5, +0.8) -> child index 3 (0=top, 1=(-,-), 2=(+,-), 3=(-,+), 4=(+,+))
    let rLeg = w.raycast(vec3(T(-3.0), T(0.5), T(0.8)), vec3(T(5.0), T(0), T(0)))
    doAssert rLeg.hit and rLeg.body == hTable and rLeg.subShapeIdx == 3'i32,
      "CMP-10 raycast leg subShapeIdx=" & $rLeg.subShapeIdx

    # Sweep sphere into tabletop (child 0)
    let sTop = w.sweepShape(sphereShape(T(0.1)), transform(identityQuat[T](), vec3(T(0), T(3.0), T(0))), vec3(T(0), T(-5.0), T(0)))
    doAssert sTop.hit and sTop.body == hTable and sTop.subShapeIdx == 0'i32,
      "CMP-10 sweep tabletop subShapeIdx=" & $sTop.subShapeIdx

    # Parallel determinism across T = 1, 2, 4, 8 on 8-table compound scene
    var refHash = 0'u64
    let dt = T(1.0 / 60.0)
    for tCount in [1, 2, 4, 8]:
      var pWorldCfg = defaultSolverConfig[T]()
      pWorldCfg.enableSleeping = false
      pWorldCfg.substeps = 4
      var pw = initWorld[T](cfg = pWorldCfg, initialBodyCap = 16)
      discard pw.createBody(defaultBodyDef[T](boxShape(vec3(T(50), T(1), T(50))), btStatic, pos = vec3(T(0), T(-1), T(0))))
      for k in 0 ..< 8:
        let x = T(k mod 4) * T(3.0) - T(4.5)
        let z = T(k div 4) * T(3.0) - T(1.5)
        discard pw.createCompoundBody(table, btDynamic, authoringPos = vec3(x, T(0.2) + T(k) * T(0.05), z), friction = T(0.6))
      var pool = initForkJoinPool(tCount)
      for _ in 0 ..< 60:
        pw.stepParallel(dt, pool)
      let h = worldStateHash(pw)
      pool.shutdown()
      if tCount == 1:
        refHash = h
      else:
        doAssert h == refHash, "CMP-10 parallel hash mismatch at T=" & $tCount
    echo "[", precName, "] CMP-10 PASS: raycast/sweep subShapeIdx exact & T=1..8 bitwise hash=", toHex(refHash, 16)

when isMainModule:
  runSuite[float32]("f32")
  runSuite[float64]("f64")
  echo "ALL CMP-1..CMP-10 GATES PASSED (f32 + f64)!"
