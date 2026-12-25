## Build Slice 49: Cartograph Shadow-Widget Deduplication Wave 3 — Verification Gates S49-1..S49-7.
##
##   S49-1 Static zero-duplication, import hygiene & layout guards across the 7 migrated src/ files
##   S49-2 Static BVH & Heightfield adversarial sweep (f32 & f64)
##   S49-3 GJK/EPA adversarial sweep & closure backward-compatibility (f32 & f64)
##   S49-4 Rotational CCD adversarial sweep (hulls, triangles both orders, fast spheres vs thin walls; f32 & f64)
##   S49-5 Dynamic BVH broadphase churn & parallel queryLeafRange parity (f32 & f64)
##   S49-6 Featherstone spatial algebra & articulation ABA/RNEA/impulse adversarial sweep (f32 & f64)
##   S49-7 End-to-end PhysicsWorld[T].step() & stepParallel(T=1,4,8) bitwise worldStateHash parity (f32 & f64)

import std/[unittest, os, strutils, math, algorithm]
import nim_physics
import nim_physics/collision/[static_bvh, heightfield, gjk_epa, rotational_ccd, broadphase, shapes]
import nim_physics/dynamics/[spatial, articulation]

const
  RepoRoot = parentDir(parentDir(currentSourcePath()))
  SrcRoot = RepoRoot / "src" / "nim_physics"

proc codeOnly(text: string): string =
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

# =============================================================================
# S49-1: Static Zero-Duplication, Import Hygiene & Layout Guards
# =============================================================================
suite "Slice 49 — S49-1: Static Zero-Duplication, Import Hygiene & Layout Guards":
  test "all 7 migrated src/ files use exact 'from cg/... as cg... import nil' and zero unqualified cg imports":
    const Migrated = [
      ("collision/static_bvh.nim", "universal_static_bvh3d_nim", "static_bvh3d_lib", "cgBvh"),
      ("collision/heightfield.nim", "universal_heightfield3d_nim", "heightfield3d_lib", "cgHf"),
      ("collision/gjk_epa.nim", "universal_gjk_epa3d_nim", "gjk_epa3d_lib", "cgGjk"),
      ("collision/rotational_ccd.nim", "universal_rotational_ccd3d_nim", "rotational_ccd3d_lib", "cgRccd"),
      ("collision/broadphase.nim", "universal_dynamic_bvh3d_nim", "dynamic_bvh3d_lib", "cgDbvh"),
      ("dynamics/spatial.nim", "universal_featherstone_aba_nim", "featherstone_aba_lib", "cgAba"),
      ("dynamics/articulation.nim", "universal_featherstone_aba_nim", "featherstone_aba_lib", "cgAba"),
    ]
    for (f, w, lib, alias) in Migrated:
      let text = readFile(SrcRoot / f)
      check hasHygieneImport(text, w, lib, alias)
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

  test "compile-time static: doAssert sizeof/offsetOf layout guards present":
    const GuardedFiles = [
      "collision/static_bvh.nim",
      "collision/heightfield.nim",
      "collision/gjk_epa.nim",
      "collision/rotational_ccd.nim",
      "collision/broadphase.nim",
      "dynamics/spatial.nim",
      "dynamics/articulation.nim",
    ]
    for f in GuardedFiles:
      let code = codeOnly(readFile(SrcRoot / f))
      check code.contains("static:")
      check code.contains("doAssert sizeof(")
    for f in ["collision/static_bvh.nim", "collision/heightfield.nim", "collision/gjk_epa.nim", "collision/broadphase.nim", "dynamics/articulation.nim"]:
      let code = codeOnly(readFile(SrcRoot / f))
      check code.contains("offsetOf(")

  test "removed shadow implementation markers do not reappear in migrated files":
    const FileMarkers = [
      ("collision/static_bvh.nim", @["SahBin", "EdgeRecord", "computeActiveEdges", "buildSubtree"]),
      ("collision/heightfield.nim", @["tDeltaX", "tMaxX", "stepX"]),
      ("collision/gjk_epa.nim", @["closestOnSegment", "closestOnTriangle", "pointOutsidePlane", "EpaFace = object"]),
      ("collision/rotational_ccd.nim", @["voronoiTriangle", "solveSimplex"]),
      ("collision/broadphase.nim", @["growPool", "insertLeaf", "rotateNode", "freeNode"]),
      ("dynamics/spatial.nim", @["l00 = sqrt", "rxHat = rx"]),
      ("dynamics/articulation.nim", @["proc nextStamp", "art.rneaF[p] = art.rneaF[p]"]),
    ]
    for (f, markers) in FileMarkers:
      let code = codeOnly(readFile(SrcRoot / f))
      for m in markers:
        check not code.contains(m)

# =============================================================================
# Precision-Generic Adversarial Suites (S49-2 .. S49-7)
# =============================================================================
proc runPrecisionSuite[T: SomeFloat](label: string) =
  let tol = when T is float32: T(1e-3) else: T(1e-9)

  suite "Slice 49 — S49-2: Static BVH & Heightfield Adversarial Sweep (" & label & ")":
    test "degenerate, empty, single-tri, and random-soup meshes + truncated AABB buffers":
      let emptyMesh = buildStaticTriMesh[T](@[], @[])
      var buf4: array[4, int32]
      check queryAabbInto(emptyMesh, aabb(vec3(T(-1), T(-1), T(-1)), vec3(T(1), T(1), T(1))), buf4) == 0
      check not raycastTriMesh(emptyMesh, vec3(T(0), T(1), T(0)), vec3(T(0), T(-2), T(0))).hit

      # Collinear degenerate triangle + valid triangle
      let degenVerts = @[
        vec3(T(0), T(0), T(0)), vec3(T(1), T(0), T(0)), vec3(T(2), T(0), T(0)),
        vec3(T(0), T(0), T(1)), vec3(T(1), T(0), T(1)), vec3(T(0), T(0), T(2)),
      ]
      let degenMesh = buildStaticTriMesh(degenVerts, @[[0'i32, 1, 2], [3'i32, 4, 5]])
      let rHit = raycastTriMesh(degenMesh, vec3(T(0.25), T(1), T(1.25)), vec3(T(0), T(-2), T(0)))
      check rHit.hit and rHit.triIdx == 1'i32

      # Random soup + truncated AABB output buffer
      var sVerts: seq[Vec3[T]] = @[]
      var sIdx: seq[array[3, int32]] = @[]
      var st = 0x123456789ABCDEF0'u64
      proc nextF(): T =
        st = st * 6364136223846793005'u64 + 1442695040888963407'u64
        T(float64(st shr 11) / 9007199254740992.0)
      for i in 0 ..< 40:
        let ox = nextF() * T(2)
        let oy = nextF() * T(2)
        let oz = nextF() * T(2)
        let b = int32(sVerts.len)
        sVerts.add(vec3(ox, oy, oz))
        sVerts.add(vec3(ox + T(0.3), oy, oz))
        sVerts.add(vec3(ox, oy, oz + T(0.3)))
        sIdx.add([b, b + 1, b + 2])
      let soup = buildStaticTriMesh(sVerts, sIdx)
      let fullQ = aabb(vec3(T(-1), T(-1), T(-1)), vec3(T(4), T(4), T(4)))
      var fullBuf: array[64, int32]
      let nFull = queryAabbInto(soup, fullQ, fullBuf)
      check nFull == 40
      var truncBuf: array[5, int32]
      let nTrunc = queryAabbInto(soup, fullQ, truncBuf)
      check nTrunc == 5

    test "anisotropic heightfield, 1e4 m far origin, active-edge masks, and toStaticTriMesh raycast parity":
      let nx = 9
      let nz = 7
      var heights = newSeq[T](nx * nz)
      for iz in 0 ..< nz:
        for ix in 0 ..< nx:
          heights[iz * nx + ix] = sin(T(ix) * T(0.5)) * T(0.4) + cos(T(iz) * T(0.4)) * T(0.3)
      let farOrg = vec3(T(1e4), T(0), T(-1e4))
      let hf = initHeightField[T](nx, nz, T(0.75), T(1.35), heights, farOrg)
      let tm = toStaticTriMesh(hf)
      # Active edge masks on flat vs curved interior cells
      check activeEdgeMaskAt(hf, 0, 0, false) <= ActiveEdgeAll
      let q = queryAabbCells(hf, aabb(farOrg + vec3(T(0.5), T(-5), T(0.5)), farOrg + vec3(T(3.0), T(5), T(4.0))))
      check q.valid and q.minCx >= 0 and q.maxCx < int32(nx - 1)
      # Raycast parity against toStaticTriMesh across 36 rays
      var matched = 0
      for iz in 1 .. 6:
        for ix in 1 .. 6:
          let o = farOrg + vec3(T(ix) * T(0.83), T(4.0), T(iz) * T(1.07))
          let d = vec3(T(0.1), T(-8.0), T(-0.05))
          let hHf = raycastHeightField(hf, o, d)
          let hTm = raycastTriMesh(tm, o, d)
          check hHf.hit == hTm.hit
          if hHf.hit:
            check abs(hHf.fraction - hTm.fraction) <= (when T is float32: T(5e-3) else: T(1e-9))
            inc matched
      check matched >= 25

  suite "Slice 49 — S49-3: GJK/EPA Adversarial Sweep (" & label & ")":
    test "all shape kinds, convex margins, 20:1 aspect ratios, 1e4 m offsets, gjkClosestShapes & closure compat":
      let hullVerts = @[
        vec3(T(-0.3), T(-0.2), T(-0.2)), vec3(T(0.3), T(-0.2), T(-0.2)),
        vec3(T(0.3), T(0.2), T(-0.2)), vec3(T(-0.3), T(0.2), T(-0.2)),
        vec3(T(0), T(0), T(0.4)),
      ]
      let shapes = [
        sphereShape[T](T(0.35)),
        boxShape[T](vec3(T(2.0), T(0.1), T(0.5)), T(0.02)), # 20:1 aspect ratio
        capsuleShape[T](T(0.4), T(0.2)),
        convexHullShape[T](hullVerts, T(0.02)),
      ]
      let farOffset = vec3(T(1e4), T(-1e4), T(1e4))
      for i in 0 ..< shapes.len:
        for j in 0 ..< shapes.len:
          let xfA = transform(identityQuat[T](), farOffset)
          let xfBsep = transform(identityQuat[T](), farOffset + vec3(T(5.0), T(0), T(0)))
          let gSep = gjkClosestShapes(shapes[i], xfA, shapes[j], xfBsep)
          let mSep = gjkEpaConvexMargin(shapes[i], xfA, shapes[j], xfBsep)
          check not gSep.intersecting
          check not mSep.hit
          let xfBpen = transform(identityQuat[T](), farOffset + vec3(T(0.05), T(0), T(0)))
          let gPen = gjkClosestShapes(shapes[i], xfA, shapes[j], xfBpen)
          let mPen = gjkEpaConvexMargin(shapes[i], xfA, shapes[j], xfBpen)
          check gPen.intersecting
          check mPen.hit and mPen.depth > T(0)

      # Closure backward-compatibility (gjkClosestPoints + epaPenetration)
      let sA = boxShape[T](vec3(T(0.5), T(0.5), T(0.5)))
      let sB = boxShape[T](vec3(T(0.5), T(0.5), T(0.5)))
      let xfA = identityTransform[T]()
      let xfB = transform(identityQuat[T](), vec3(T(0.8), T(0), T(0)))
      let fA: SupportFn[T] = proc(d: Vec3[T]): Vec3[T] = supportWorld(sA, xfA, d)
      let fB: SupportFn[T] = proc(d: Vec3[T]): Vec3[T] = supportWorld(sB, xfB, d)
      let gClo = gjkClosestPoints(fA, fB, vec3(T(1), T(0), T(0)))
      check gClo.intersecting
      let eClo = epaPenetration(fA, fB, gClo)
      check eClo.status == esConverged
      check abs(eClo.depth - T(0.2)) <= (when T is float32: T(1e-3) else: T(1e-9))

  suite "Slice 49 — S49-4: Rotational CCD Adversarial Sweep (" & label & ")":
    test "hulls with localXf, TriShape both orders, and fast spheres vs thin walls (0 tunneling)":
      let hullVerts = @[
        vec3(T(-0.2), T(-0.1), T(-0.1)), vec3(T(0.2), T(-0.1), T(-0.1)),
        vec3(T(0.2), T(0.1), T(-0.1)), vec3(T(-0.2), T(0.1), T(-0.1)),
        vec3(T(0), T(0), T(0.25)),
      ]
      let hull = convexHullShape[T](hullVerts, T(0.01))
      let tri = triShape[T](vec3(T(0), T(-2), T(-2)), vec3(T(0), T(2), T(-2)), vec3(T(0), T(0), T(2)))
      let mHull = RigidMotion[T](
        pos0: vec3(T(-1.0), T(0), T(0)), rot0: identityQuat[T](),
        disp: vec3(T(2.5), T(0), T(0)), dTheta: vec3(T(0), T(1.2), T(0.5)),
        localXf: transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.3)), vec3(T(0.05), T(0), T(0))),
      )
      let mTri = RigidMotion[T](
        pos0: zeroVec3[T](), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T](),
      )
      let rCT = toiQApca(hull, mHull, tri, mTri)
      let rTC = toiQApca(tri, mTri, hull, mHull)
      check rCT.status == tsHit and rCT.toi > T(0) and rCT.toi < T(1)
      check rTC.status == tsHit and abs(rCT.toi - rTC.toi) <= (when T is float32: T(1e-3) else: T(1e-6))
      let sw = sweptRotationalAabb(hull, mHull)
      check sw.min.x <= T(-1.0) and sw.max.x >= T(1.0)

      # Fast spheres r in {0.02, 0.05, 0.10, 0.25} at v in {20, 60, 150, 300} m/s vs thin static wall
      let wall = boxShape[T](vec3(T(0.01), T(2.0), T(2.0)))
      let mWall = RigidMotion[T](
        pos0: zeroVec3[T](), rot0: identityQuat[T](),
        disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T](),
      )
      let dt = T(1.0 / 60.0)
      var tunneled = 0
      for r in [T(0.02), T(0.05), T(0.10), T(0.25)]:
        for v in [T(20), T(60), T(150), T(300)]:
          let sp = sphereShape[T](r)
          let mSp = RigidMotion[T](
            pos0: vec3(T(-r - T(0.05)), T(0), T(0)), rot0: identityQuat[T](),
            disp: vec3(v * dt, T(0), T(0)), dTheta: vec3(T(0), T(0), T(2.0)),
            localXf: identityTransform[T](),
          )
          let res = toiQApca(sp, mSp, wall, mWall)
          if res.status != tsHit or res.toi < T(0) or res.toi > T(1):
            inc tunneled
          else:
            let xAtToi = mSp.pos0.x + mSp.disp.x * res.toi
            if xAtToi > T(0.01): inc tunneled
      check tunneled == 0

  suite "Slice 49 — S49-5: Dynamic BVH Broadphase Churn & Parallel queryLeafRange Parity (" & label & ")":
    test "500-proxy insert/remove/update churn, queryAabbLeaves == queryAabb, and queryLeafRange == queryPairs":
      var tree = initDynamicBvh[T](initialCapacity = 64, fatMargin = T(0.1))
      var proxies = newSeq[ProxyId](500)
      var st = 0xCAFEBABE12345678'u64
      proc nextF(): T =
        st = st * 6364136223846793005'u64 + 1442695040888963407'u64
        T(float64(st shr 11) / 9007199254740992.0)
      for i in 0 ..< 500:
        let x = nextF() * T(15)
        let y = nextF() * T(15)
        let z = nextF() * T(15)
        proxies[i] = tree.insert(int32(i), aabb(vec3(x, y, z), vec3(x + T(1.2), y + T(1.2), z + T(1.2))))
      check tree.leafCount == 500
      # Churn: remove 100, update 200, re-insert 100
      for i in 0 ..< 100:
        tree.remove(proxies[i])
      check tree.leafCount == 400
      for i in 100 ..< 300:
        let x = nextF() * T(15)
        let y = nextF() * T(15)
        let z = nextF() * T(15)
        discard tree.update(proxies[i], aabb(vec3(x, y, z), vec3(x + T(1.2), y + T(1.2), z + T(1.2))), vec3(T(0.2), T(-0.1), T(0.1)))
      for i in 0 ..< 100:
        let x = nextF() * T(15)
        let y = nextF() * T(15)
        let z = nextF() * T(15)
        proxies[i] = tree.insert(int32(i), aabb(vec3(x, y, z), vec3(x + T(1.2), y + T(1.2), z + T(1.2))))
      check tree.leafCount == 500

      # queryAabbLeaves == queryAabb
      let qb = aabb(vec3(T(3), T(3), T(3)), vec3(T(9), T(9), T(9)))
      var idsA, idsB: seq[int32] = @[]
      tree.queryAabb(qb, idsA)
      for id in tree.queryAabbLeaves(qb): idsB.add(id)
      idsA.sort(); idsB.sort()
      check idsA == idsB

      # Multi-chunk queryLeafRange union + sort == single-call queryPairs
      var refPairs: seq[BodyPair] = @[]
      tree.queryPairs(refPairs)
      for i in 1 ..< refPairs.len:
        check refPairs[i - 1] < refPairs[i]
      let poolLen = tree.nodePoolLen()
      var merged, chunk: seq[BodyPair] = @[]
      var stack: seq[int32] = @[]
      for c in 0'i32 ..< 8'i32:
        let lo = (c * poolLen) div 8'i32
        let hi = ((c + 1'i32) * poolLen) div 8'i32
        tree.queryLeafRange(lo, hi, chunk, stack)
        for p in chunk: merged.add(p)
      var scratch: seq[BodyPair] = @[]
      sortBodyPairsRadix(merged, scratch)
      check merged == refPairs

  suite "Slice 49 — S49-6: Featherstone Spatial Algebra & Articulation ABA/RNEA/Impulse (" & label & ")":
    test "fixed & floating bases, branching ragdoll, all 4 joint kinds, dtImplicit, RNEA(ABA)==tau, impulse SPD":
      proc diagBoxI(m, hx, hy, hz: T): Mat3[T] =
        let iv = boxInertia(m, vec3(hx, hy, hz))
        mat3FromColumns(vec3(iv.x, T(0), T(0)), vec3(T(0), iv.y, T(0)), vec3(T(0), T(0), iv.z))

      for floating in [false, true]:
        var art = initArticulation[T](floatingBase = floating)
        let iBox = diagBoxI(T(2.0), T(0.2), T(0.15), T(0.12))
        let r0 = art.addLink(defaultArtLinkDef[T](-1'i32, ajFixed, T(2.0), iBox))
        var d1 = defaultArtLinkDef[T](r0, ajRevolute, T(1.2), iBox,
          xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.35), T(0), T(0))),
          com = vec3(T(0.15), T(0), T(0)))
        d1.stiffness = T(50); d1.damping = T(5)
        let r1 = art.addLink(d1)
        var d2 = defaultArtLinkDef[T](r1, ajPrismatic, T(0.8), iBox,
          xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.3), T(0), T(0))))
        d2.stiffness = T(20); d2.damping = T(2)
        discard art.addLink(d2)
        var d3 = defaultArtLinkDef[T](r0, ajSpherical, T(0.9), iBox,
          xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(-0.3), T(0.1), T(0))))
        d3.stiffness = T(30); d3.damping = T(3)
        discard art.addLink(d3)
        art.finalizeArticulation()
        for j in 0 ..< art.nV:
          art.dq[j] = T(0.2) * T(j + 1) - T(0.3)
          art.tau[j] = T(0.5) * T((j mod 3) - 1)
        let g = vec3(T(0), T(-9.81), T(0))

        # RNEA(ABA(q, dq, tau)) == tau for dtImplicit = 0
        var bAcc = zeroSpatialVec[T]()
        var ddq = newSeq[T](art.nV)
        computeAba(art, g, bAcc, ddq, dtImplicit = T(0))
        var bForce = zeroSpatialVec[T]()
        var tauOut = newSeq[T](art.nV)
        computeRnea(art, g, bAcc, ddq, bForce, tauOut)
        for j in 0 ..< art.nV:
          check abs(tauOut[j] - art.tau[j]) <= tol

        # Implicit PD dtImplicit = 1/60 finite & bounded
        computeAba(art, g, bAcc, ddq, dtImplicit = T(1.0 / 60.0))
        for j in 0 ..< art.nV:
          check classify(ddq[j]) notin {fcNan, fcInf, fcNegInf}

        # Impulse-response SPD & symmetry on leaf link
        let f1 = spatialVec(vec3(T(0.2), T(-0.1), T(0.3)), vec3(T(0.5), T(0.4), T(-0.2)))
        let f2 = spatialVec(vec3(T(-0.3), T(0.4), T(0.1)), vec3(T(-0.2), T(0.6), T(0.3)))
        let dv1 = querySpatialImpulseResponse(art, 3, f1)
        let dv2 = querySpatialImpulseResponse(art, 3, f2)
        check dot(f1, dv1) > T(0)
        check dot(f2, dv2) > T(0)
        check abs(dot(f1, dv2) - dot(f2, dv1)) <= tol

  suite "Slice 49 — S49-7: End-to-End PhysicsWorld[T].step() & stepParallel(T=1,4,8) Bitwise Parity (" & label & ")":
    test "multi-feature world (TriMesh + HeightField + convex/compound + CCD + DynamicBvh + Featherstone + cloth)":
      proc diagBoxI(m, hx, hy, hz: T): Mat3[T] =
        let iv = boxInertia(m, vec3(hx, hy, hz))
        mat3FromColumns(vec3(iv.x, T(0), T(0)), vec3(T(0), iv.y, T(0)), vec3(T(0), T(0), iv.z))

      proc buildAndRun(threads: int): tuple[hash: uint64, clothHash: uint64, fastX: T, boxY: T, artY: T, clothY: T] =
        var w = initWorld[T]()
        # 1. Static TriMesh floor slab
        let mVerts = @[
          vec3(T(-15), T(0), T(-15)), vec3(T(15), T(0), T(-15)),
          vec3(T(15), T(0), T(15)), vec3(T(-15), T(0), T(15)),
        ]
        let triMesh = buildStaticTriMesh(mVerts, @[[0'i32, 2, 1], [0'i32, 3, 2]])
        discard w.createStaticTriMeshBody(triMesh, zeroVec3[T]())
        # 2. HeightField ridge offset to +x
        var hfH = newSeq[T](25)
        for i in 0 ..< 25: hfH[i] = T(0.05) * sin(T(i))
        let hf = initHeightField[T](5, 5, T(1.0), T(1.0), hfH, vec3(T(6), T(0), T(-2)))
        discard w.createHeightFieldBody(hf, zeroVec3[T]())
        # 3. Thin static wall + fast CCD sphere
        discard w.createStaticBox(vec3(T(0.02), T(2.0), T(2.0)), vec3(T(-4.0), T(2.0), T(0.0)))
        let fastSphere = w.createSphereBody(T(0.08), vec3(T(-4.3), T(2.0), T(0.0)), mass = T(1.0), ccdEnabled = true)
        discard w.setBodyLinVel(fastSphere, vec3(T(120.0), T(0.0), T(0.0)))
        # 4. Convex boxes + compound body
        let b1 = w.createBoxBody(vec3(T(0.4), T(0.4), T(0.4)), vec3(T(0.0), T(1.5), T(0.0)), mass = T(1.0))
        let cmpBuilt = buildCompoundShape(@[
          CompoundChildInput[T](shape: boxShape[T](vec3(T(0.3), T(0.1), T(0.3))), localXf: identityTransform[T](), mass: T(0.5)),
          CompoundChildInput[T](shape: sphereShape[T](T(0.15)), localXf: transform(identityQuat[T](), vec3(T(0), T(0.25), T(0))), mass: T(0.5)),
        ])
        discard w.createCompoundBody(cmpBuilt, authoringPos = vec3(T(1.5), T(1.5), T(0.0)))
        # 5. Featherstone floating articulation
        var art = initArticulation[T](floatingBase = true)
        let iBox = diagBoxI(T(1.5), T(0.15), T(0.15), T(0.15))
        var l0 = defaultArtLinkDef[T](-1'i32, ajFixed, T(1.5), iBox)
        l0.hasCollider = true
        l0.shape = boxShape[T](vec3(T(0.15), T(0.15), T(0.15)))
        let r0 = art.addLink(l0)
        var l1 = defaultArtLinkDef[T](r0, ajRevolute, T(0.8), iBox,
          xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.35), T(0), T(0))))
        l1.hasCollider = true
        l1.shape = boxShape[T](vec3(T(0.12), T(0.12), T(0.12)))
        discard art.addLink(l1)
        art.finalizeArticulation()
        art.basePos = vec3(T(0.0), T(1.8), T(2.5))
        discard w.addArticulation(art)
        # 6. Soft cloth patch
        let clothMesh = clothGrid[T](5, 5, T(0.25), T(0.25), vec3(T(-1.5), T(1.6), T(2.0)))
        var sb = initClothSoftBody[T](clothMesh, arealDensity = T(0.2))
        let floorPlanes = [SoftPlane[T](normal: vec3(T(0), T(1), T(0)), offset: T(0))]
        let sbCfg = defaultSoftSolverConfig[T]()

        let dt = T(1.0 / 60.0)
        if threads == 0:
          for _ in 0 ..< 25:
            w.step(dt)
            sb.stepSoftBody(dt, planes = floorPlanes, cfg = sbCfg)
        else:
          var pool = initForkJoinPool(threads)
          defer: pool.shutdown()
          for _ in 0 ..< 25:
            w.stepParallel(dt, pool)
            sb.stepSoftBodyParallel(dt, pool, planes = floorPlanes, cfg = sbCfg)

        var sh = initStateHasher()
        for p in sb.localPos: sh.update(p)
        let pFast = w.bodyPos(fastSphere)
        let pBox = w.bodyPos(b1)
        let pArt = w.articulations[0].basePos
        let pCloth = sb.localPos[0] + sb.origin
        (w.worldStateHash(), sh.finish(), pFast.x, pBox.y, pArt.y, pCloth.y)

      let rS = buildAndRun(0)
      let r1 = buildAndRun(1)
      let r4 = buildAndRun(4)
      let r8 = buildAndRun(8)
      check rS.hash == r1.hash
      check rS.hash == r4.hash
      check rS.hash == r8.hash
      check r1.clothHash == r4.clothHash
      check r1.clothHash == r8.clothHash
      check classify(rS.fastX) notin {fcNan, fcInf, fcNegInf}
      check rS.fastX < T(-3.98) # Did not tunnel through wall at x=-4.0
      check rS.boxY > T(-0.1) and rS.boxY < T(2.0)
      check rS.artY > T(-0.1) and rS.artY < T(2.5)
      check rS.clothY > T(-0.2) and rS.clothY < T(2.5)

runPrecisionSuite[float32]("float32")
runPrecisionSuite[float64]("float64")
