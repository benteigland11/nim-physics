## Build Slice 9 Verification Suite (Gates S9-1 .. S9-8) across float32 & float64:
## - S9-1: StaticBvh AABB parity (500 queries on 32x32 terrain) & node size (32B f32 / 56B f64)
## - S9-2: Woop (2013) watertight ray-triangle (0/100,000 seam leaks) & BVH raycast parity (0/500)
## - S9-3: Jolt ActiveEdges ghost-collision elimination (sphere/box/capsule) & 90-deg ledge preservation
## - S9-4: HeightField O(1) AABB, Amanatides-Woo DDA raycast, & analytical activeEdgeMaskAt parity
## - S9-5: Convex-Triangle narrowphase (2-pt flat capsule, 4-pt flat box, hull GJK+EPA, 15-deg clustering)
## - S9-6: PhysicsWorld terrain dynamics, raycast/sweepShape, destroyBody swap-remove AABB,
##         & 100% bitwise FNV-1a parallel determinism (serial vs T=1,2,4,8)
## - S9-8: Parallel cloth_swept_ccd bitwise FNV-1a determinism across T=1,2,4,8

import std/[algorithm, math, unittest]
import nim_physics

type
  LcgRng = object
    state: uint64

proc initRng(seed: uint64): LcgRng =
  LcgRng(state: seed)

proc nextU32(r: var LcgRng): uint32 =
  r.state = r.state * 6364136223846793005'u64 + 1442695040888963407'u64
  uint32(r.state shr 32)

proc nextFloat[T: SomeFloat](r: var LcgRng; lo, hi: T): T =
  let u = T(r.nextU32()) / T(high(uint32))
  lo + (hi - lo) * u

proc buildUndulatingHeightField[T: SomeFloat](cellsX, cellsZ: int): HeightField[T] =
  let nx = cellsX + 1
  let nz = cellsZ + 1
  var heights = newSeq[T](nx * nz)
  for iz in 0 ..< nz:
    for ix in 0 ..< nx:
      let x = T(ix) * T(0.5)
      let z = T(iz) * T(0.5)
      heights[iz * nx + ix] = T(0.8) * sin(x * T(0.45)) * cos(z * T(0.35)) + T(0.25) * cos((x + z) * T(0.7))
  initHeightField(nx, nz, T(0.5), T(0.5), heights, vec3(-T(cellsX) * T(0.25), T(0), -T(cellsZ) * T(0.25)))

proc buildFlatFloorMesh[T: SomeFloat](cellsX, cellsZ: int; cellSize: T): StaticTriMesh[T] =
  let nx = cellsX + 1
  let nz = cellsZ + 1
  var heights = newSeq[T](nx * nz) # all zero
  let hf = initHeightField(nx, nz, cellSize, cellSize, heights, vec3(T(-cellsX) * cellSize * T(0.5), T(0), T(-cellsZ) * cellSize * T(0.5)))
  toStaticTriMesh(hf)

proc buildStepMesh[T: SomeFloat](): StaticTriMesh[T] =
  ## Flat floor y=0 for x in [-4, 1], then a 90-degree vertical convex step up to y=1 for x in [1, 4].
  let verts = [
    # Floor: x in [-4, 1], y = 0, z in [-3, 3]
    vec3(T(-4), T(0), T(-3)), # 0
    vec3(T(1),  T(0), T(-3)), # 1
    vec3(T(1),  T(0), T(3)),  # 2
    vec3(T(-4), T(0), T(3)),  # 3
    # Vertical step riser at x = 1, y in [0, 1], normal = (-1, 0, 0)
    vec3(T(1),  T(1), T(-3)), # 4
    vec3(T(1),  T(1), T(3)),  # 5
    # Upper plateau: x in [1, 4], y = 1
    vec3(T(4),  T(1), T(-3)), # 6
    vec3(T(4),  T(1), T(3)),  # 7
  ]
  let indices = [
    # Floor (+Y normal)
    [0'i32, 3'i32, 2'i32],
    [0'i32, 2'i32, 1'i32],
    # Riser (-X normal): v1=(1,0,-3), v2=(1,0,3), v5=(1,1,3), v4=(1,1,-3)
    # cross(v2-v1, v5-v1) = cross((0,0,6), (0,1,6)) = (-6, 0, 0) => -X!
    [1'i32, 2'i32, 5'i32],
    [1'i32, 5'i32, 4'i32],
    # Upper plateau (+Y normal)
    [4'i32, 5'i32, 7'i32],
    [4'i32, 7'i32, 6'i32],
  ]
  buildStaticTriMesh(verts, indices)

proc buildVTroughMesh[T: SomeFloat](): StaticTriMesh[T] =
  ## 90-degree V-trough running along Z:
  ## Left wall slopes up at 45 deg to (-4, 4), normal (+0.707, +0.707, 0)
  ## Right wall slopes up at 45 deg to (+4, 4), normal (-0.707, +0.707, 0)
  let verts = [
    vec3(T(0),  T(0), T(-4)), # 0 center-north
    vec3(T(0),  T(0), T(4)),  # 1 center-south
    vec3(T(-4), T(4), T(-4)), # 2 left-north
    vec3(T(-4), T(4), T(4)),  # 3 left-south
    vec3(T(4),  T(4), T(-4)), # 4 right-north
    vec3(T(4),  T(4), T(4)),  # 5 right-south
  ]
  let indices = [
    # Left wall: v2->v3=(0,0,8), v1-v2=(4,-4,8) => cross=(32, 32, 0) (+X,+Y)
    [2'i32, 3'i32, 1'i32],
    [2'i32, 1'i32, 0'i32],
    # Right wall: v0->v1=(0,0,8), v5-v0=(4,4,8) => cross=(-32, 32, 0) (-X,+Y)
    [0'i32, 1'i32, 5'i32],
    [0'i32, 5'i32, 4'i32],
  ]
  buildStaticTriMesh(verts, indices)

proc runSlice9Suite[T: SomeFloat](label: string) =
  suite "Build Slice 9 — Static TriMesh BVH, HeightField & Terrain Narrowphase (" & label & ")":

    test "S9-1: StaticBvh node size & 500-query AABB exact parity vs brute force":
      when T is float32:
        check sizeof(StaticBvhNode[float32]) == 32
      else:
        check sizeof(StaticBvhNode[float64]) == 56

      let hf = buildUndulatingHeightField[T](32, 32)
      let mesh = toStaticTriMesh(hf)
      check mesh.indices.len == 2048

      var rng = initRng(0x591_0001'u64)
      var bvhOut: array[2048, int32]
      var bruteOut = newSeqOfCap[int32](256)

      for _ in 0 ..< 500:
        let cx = rng.nextFloat(T(-9), T(9))
        let cy = rng.nextFloat(T(-2), T(2))
        let cz = rng.nextFloat(T(-9), T(9))
        let hx = rng.nextFloat(T(0.1), T(2.0))
        let hy = rng.nextFloat(T(0.1), T(1.5))
        let hz = rng.nextFloat(T(0.1), T(2.0))
        let q = aabb(vec3(cx - hx, cy - hy, cz - hz), vec3(cx + hx, cy + hy, cz + hz))

        let nBvh = queryAabbInto(mesh, q, bvhOut)
        var bvhSorted = newSeq[int32](nBvh)
        for i in 0 ..< nBvh: bvhSorted[i] = bvhOut[i]
        bvhSorted.sort()

        bruteOut.setLen(0)
        for t in 0 ..< mesh.indices.len:
          let tri = mesh.indices[t]
          let v0 = mesh.verts[tri[0]]
          let v1 = mesh.verts[tri[1]]
          let v2 = mesh.verts[tri[2]]
          let tAabb = aabb(
            vec3(min(v0.x, min(v1.x, v2.x)), min(v0.y, min(v1.y, v2.y)), min(v0.z, min(v1.z, v2.z))),
            vec3(max(v0.x, max(v1.x, v2.x)), max(v0.y, max(v1.y, v2.y)), max(v0.z, max(v1.z, v2.z))),
          )
          if overlaps(tAabb, q):
            bruteOut.add(int32(t))

        check bvhSorted == bruteOut

    test "S9-2: Woop (2013) watertight 0/100,000 seam leaks & 500-ray BVH parity":
      # Shared diagonal edge between two triangles forming a unit quad in y=0
      let v00 = vec3(T(0), T(0), T(0))
      let v10 = vec3(T(1), T(0), T(0))
      let v01 = vec3(T(0), T(0), T(1))
      let v11 = vec3(T(1), T(0), T(1))
      var rng = initRng(0x592_0002'u64)
      var leaks = 0
      for i in 0 ..< 100_000:
        let s = T(i) / T(99_999)
        let target = vec3(s, T(0), s) # right on shared diagonal v00 -> v11
        let ox = rng.nextFloat(T(-2), T(3))
        let oy = rng.nextFloat(T(0.5), T(4.0))
        let oz = rng.nextFloat(T(-2), T(3))
        let origin = vec3(ox, oy, oz)
        let dir = (target - origin) * T(2.0)
        let h0 = woopRayTriangle(origin, dir, v00, v01, v11, T(1))
        let h1 = woopRayTriangle(origin, dir, v00, v11, v10, T(1))
        if not h0.hit and not h1.hit:
          inc leaks
      check leaks == 0

      # 500 random raycasts against 32x32 undulating mesh vs brute force
      let hf = buildUndulatingHeightField[T](32, 32)
      let mesh = toStaticTriMesh(hf)
      var mismatches = 0
      for _ in 0 ..< 500:
        let orig = vec3(rng.nextFloat(T(-9), T(9)), rng.nextFloat(T(1.5), T(6.0)), rng.nextFloat(T(-9), T(9)))
        let dst = vec3(rng.nextFloat(T(-9), T(9)), rng.nextFloat(T(-3.0), T(0.5)), rng.nextFloat(T(-9), T(9)))
        let dir = dst - orig
        let bvhHit = raycastTriMesh(mesh, orig, dir, T(1))

        var bruteHit = TriRayHit[T](hit: false, triIdx: -1'i32, fraction: T(1))
        for t in 0 ..< mesh.indices.len:
          let tri = mesh.indices[t]
          let h = woopRayTriangle(orig, dir, mesh.verts[tri[0]], mesh.verts[tri[1]], mesh.verts[tri[2]], bruteHit.fraction)
          if h.hit and (not bruteHit.hit or h.fraction < bruteHit.fraction or (h.fraction == bruteHit.fraction and int32(t) < bruteHit.triIdx)):
            bruteHit.hit = true
            bruteHit.triIdx = int32(t)
            bruteHit.fraction = h.fraction

        if bvhHit.hit != bruteHit.hit or (bvhHit.hit and abs(bvhHit.fraction - bruteHit.fraction) > T(1e-5)):
          inc mismatches
      check mismatches == 0

    test "S9-3: Active-edge ghost-collision elimination (sphere/box/capsule) & 90-deg ledge preservation":
      let floorMesh = buildFlatFloorMesh[T](16, 4, T(0.75))
      let dt = T(1.0 / 60.0)

      # Test sphere, box, and horizontal capsule sliding at v = 5 m/s across tessellated floor
      let shapes = [
        (sphereShape(T(0.4)), T(0.4), identityQuat[T]()),
        (boxShape(vec3(T(0.4), T(0.4), T(0.4))), T(0.4), identityQuat[T]()),
        (capsuleShape(T(0.35), T(0.25)), T(0.25), quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(PI * 0.5))),
      ]
      for item in shapes:
        var cfg = defaultSolverConfig[T]()
        cfg.enableSleeping = false
        var w = initWorld[T](cfg = cfg)
        discard w.createStaticTriMeshBody(floorMesh, friction = T(0), restitution = T(0))
        var def = defaultBodyDef[T](item[0], btDynamic, pos = vec3(T(-4.5), item[1], T(0)), rot = item[2], mass = T(1))
        def.friction = T(0)
        def.restitution = T(0)
        def.linVel = vec3(T(5), T(0), T(0))
        let h = w.createBody(def)

        # Let settle for 45 frames (0.75s) then measure across 50 frames of crossing internal seams
        for _ in 0 ..< 45:
          w.step(dt)
        let dIdx = int(w.arena.denseIndex(h))
        w.arena.states[dIdx].linVel = vec3(T(5), T(0), T(0))
        var maxAbsVy = T(0)
        for _ in 0 ..< 50:
          w.step(dt)
          let vy = abs(w.arena.states[dIdx].linVel.y)
          if vy > maxAbsVy: maxAbsVy = vy
        let vxEnd = w.arena.states[dIdx].linVel.x
        check maxAbsVy < T(1e-4)
        check abs(vxEnd - T(5)) < T(1e-3)

      # Ledge preservation: sphere hitting 90-deg convex step at x=1 must receive opposing horizontal impulse
      let stepMesh = buildStepMesh[T]()
      var cfg = defaultSolverConfig[T]()
      cfg.enableSleeping = false
      var wStep = initWorld[T](cfg = cfg)
      discard wStep.createStaticTriMeshBody(stepMesh, friction = T(0), restitution = T(0))
      var sDef = defaultBodyDef[T](sphereShape(T(0.4)), btDynamic, pos = vec3(T(0.0), T(0.4), T(0)), mass = T(1))
      sDef.friction = T(0)
      sDef.linVel = vec3(T(5), T(0), T(0))
      let sH = wStep.createBody(sDef)
      for _ in 0 ..< 20:
        wStep.step(dt)
      let sIdx = int(wStep.arena.denseIndex(sH))
      check wStep.arena.states[sIdx].linVel.x < T(2.5)
      check wStep.arena.sims[sIdx].pos.x < T(1.0)

    test "S9-4: HeightField parity vs StaticTriMesh (AABB, DDA raycast, seam leaks, activeEdgeMaskAt)":
      let hf = buildUndulatingHeightField[T](32, 32)
      let mesh = toStaticTriMesh(hf)
      let cellsX = int(hf.nx) - 1
      let cellsZ = int(hf.nz) - 1

      # 1. Analytical activeEdgeMaskAt parity across all 2,048 triangles
      var maskMismatches = 0
      for cz in 0'i32 ..< int32(cellsZ):
        for cx in 0'i32 ..< int32(cellsX):
          for uIdx in 0 .. 1:
            let tid = (int(cz) * cellsX + int(cx)) * 2 + uIdx
            let hfMask = activeEdgeMaskAt(hf, cx, cz, uIdx == 1)
            if hfMask != mesh.activeEdges[tid]:
              inc maskMismatches
      check maskMismatches == 0

      # 2. 500 random AABB queries parity
      var rng = initRng(0x594_0004'u64)
      var bvhOut: array[2048, int32]
      var hfOut = newSeqOfCap[int32](256)
      for _ in 0 ..< 500:
        let cx = rng.nextFloat(T(-9), T(9))
        let cy = rng.nextFloat(T(-2), T(2))
        let cz = rng.nextFloat(T(-9), T(9))
        let hx = rng.nextFloat(T(0.1), T(2.0))
        let hy = rng.nextFloat(T(0.1), T(1.5))
        let hz = rng.nextFloat(T(0.1), T(2.0))
        let q = aabb(vec3(cx - hx, cy - hy, cz - hz), vec3(cx + hx, cy + hy, cz + hz))

        let nBvh = queryAabbInto(mesh, q, bvhOut)
        var bvhSorted = newSeq[int32](nBvh)
        for i in 0 ..< nBvh: bvhSorted[i] = bvhOut[i]
        bvhSorted.sort()

        hfOut.setLen(0)
        let cq = queryAabbCells(hf, q)
        if cq.valid:
          for gz in cq.minCz .. cq.maxCz:
            for gx in cq.minCx .. cq.maxCx:
              for uIdx in 0 .. 1:
                let tri = cellTriangles(hf, gx, gz, uIdx == 1)
                let tAabb = aabb(
                  vec3(min(tri[0].x, min(tri[1].x, tri[2].x)), min(tri[0].y, min(tri[1].y, tri[2].y)), min(tri[0].z, min(tri[1].z, tri[2].z))),
                  vec3(max(tri[0].x, max(tri[1].x, tri[2].x)), max(tri[0].y, max(tri[1].y, tri[2].y)), max(tri[0].z, max(tri[1].z, tri[2].z))),
                )
                if overlaps(tAabb, q):
                  hfOut.add((gz * int32(cellsX) + gx) * 2'i32 + int32(uIdx))
        hfOut.sort()
        check hfOut == bvhSorted

      # 3. 500 random Amanatides-Woo DDA raycasts parity + internal grid seam rays
      var rayMismatches = 0
      for _ in 0 ..< 500:
        let orig = vec3(rng.nextFloat(T(-9), T(9)), rng.nextFloat(T(1.5), T(6.0)), rng.nextFloat(T(-9), T(9)))
        let dst = vec3(rng.nextFloat(T(-9), T(9)), rng.nextFloat(T(-3.0), T(0.5)), rng.nextFloat(T(-9), T(9)))
        let dir = dst - orig
        let hHf = raycastHeightField(hf, orig, dir, T(1))
        let hMesh = raycastTriMesh(mesh, orig, dir, T(1))
        if hHf.hit != hMesh.hit or (hHf.hit and abs(hHf.fraction - hMesh.fraction) > T(1e-5)):
          inc rayMismatches
      check rayMismatches == 0

      # Seam rays aimed directly at internal grid lines and vertices
      var seamMisses = 0
      for iz in 1 ..< cellsZ:
        for ix in 1 ..< cellsX:
          let p = vertexAt(hf, int32(ix), int32(iz))
          let orig = vec3(p.x + T(0.25), p.y + T(3.0), p.z - T(0.25))
          let dir = (p - orig) * T(2.0)
          let h = raycastHeightField(hf, orig, dir, T(1))
          if not h.hit:
            inc seamMisses
      check seamMisses == 0

    test "S9-5: Convex-Triangle narrowphase (capsule 2-pt, box 4-pt, hull GJK+EPA, 15-deg clustering)":
      let floorMesh = buildFlatFloorMesh[T](4, 4, T(1.0))
      var outM: array[MaxTerrainManifolds, ContactManifold[T]]
      let xfId = identityTransform[T]()

      # Flat capsule on single large triangle -> exact 2 contacts on 1 manifold
      let singleTriFloor = buildStaticTriMesh(
        [vec3(T(-5), T(0), T(-5)), vec3(T(-5), T(0), T(5)), vec3(T(5), T(0), T(5))],
        [[0'i32, 1'i32, 2'i32]],
      )
      let cap = capsuleShape(T(0.25), T(0.5))
      let xfCap = transform(quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(PI * 0.5)), vec3(T(-1.0), T(0.22), T(1.0)))
      let nCap = collideConvexVsTriMesh(cap, xfCap, singleTriFloor, xfId, T(0.02), outM)
      check nCap == 1
      check outM[0].count == 2

      # Flat box spanning multiple triangles -> collapses to 1 manifold with 4 corner contacts
      let bx = boxShape(vec3(T(0.8), T(0.5), T(0.8)))
      let xfBox = transform(identityQuat[T](), vec3(T(0), T(0.47), T(0)))
      let nBox = collideConvexVsTriMesh(bx, xfBox, floorMesh, xfId, T(0.02), outM)
      check nBox == 1
      check outM[0].count == 4
      check abs(outM[0].normal.y - T(1)) < T(1e-4)

      # ConvexHull (octahedron) GJK + stack EPA
      let octVerts = [
        vec3(T(0.5), T(0), T(0)), vec3(T(-0.5), T(0), T(0)),
        vec3(T(0), T(0.5), T(0)), vec3(T(0), T(-0.5), T(0)),
        vec3(T(0), T(0), T(0.5)), vec3(T(0), T(0), T(-0.5)),
      ]
      let hull = convexHullShape(octVerts)
      let xfHull = transform(identityQuat[T](), vec3(T(0.25), T(0.45), T(0.25)))
      let nHull = collideConvexVsTriMesh(hull, xfHull, floorMesh, xfId, T(0.02), outM)
      check nHull == 1
      check outM[0].count >= 1
      check outM[0].points[0].penetration > T(0.03)
      check outM[0].normal.y > T(0.95)

      # 90-degree V-trough preserves 2 orthogonal manifolds
      let troughMesh = buildVTroughMesh[T]()
      let sBox = boxShape(vec3(T(0.5), T(0.5), T(0.5)))
      let xfTrough = transform(identityQuat[T](), vec3(T(0), T(0.65), T(0)))
      let nTrough = collideConvexVsTriMesh(sBox, xfTrough, troughMesh, xfId, T(0.02), outM)
      check nTrough == 2
      check abs(dot(outM[0].normal, outM[1].normal)) < T(1e-4)

    test "S9-6: PhysicsWorld terrain dynamics, queries, destroyBody AABB, & bitwise parallel determinism":
      let hf = buildUndulatingHeightField[T](16, 16)
      let mesh = toStaticTriMesh(hf)
      let dt = T(1.0 / 60.0)

      # 1. Dynamic settling + raycast + sweepShape + destroyBody swap-remove on HeightField & TriMesh
      for useHf in [false, true]:
        var cfg = defaultSolverConfig[T]()
        cfg.enableSleeping = false
        var w = initWorld[T](cfg = cfg)
        # Create a dummy body FIRST, then terrain body LAST, then destroy dummy so terrain swap-removes into denseIdx 0
        let dummy = w.createBody(defaultBodyDef[T](sphereShape(T(0.2)), btDynamic, pos = vec3(T(50), T(50), T(50))))
        let tHandle =
          if useHf: w.createHeightFieldBody(hf)
          else: w.createStaticTriMeshBody(mesh)
        check w.destroyBody(dummy)

        # Raycast & sweepShape must still hit terrain after swap-remove
        let rh = w.raycast(vec3(T(0), T(5), T(0)), vec3(T(0), T(-10), T(0)))
        check rh.hit
        check rh.body == tHandle

        let sh = w.sweepShape(sphereShape(T(0.3)), transform(identityQuat[T](), vec3(T(0), T(5), T(0))), vec3(T(0), T(-10), T(0)))
        check sh.hit
        check sh.body == tHandle

        # Drop 3 stacked boxes + 1 rolling sphere
        var handles: seq[BodyHandle] = @[]
        for k in 0 ..< 3:
          handles.add(w.createBody(defaultBodyDef[T](
            boxShape(vec3(T(0.35), T(0.35), T(0.35))),
            btDynamic,
            pos = vec3(T(0), T(1.5) + T(k) * T(0.75), T(0)),
            mass = T(1),
          )))
        handles.add(w.createBody(defaultBodyDef[T](
          sphereShape(T(0.35)),
          btDynamic,
          pos = vec3(T(2.5), T(2.0), T(1.0)),
          mass = T(1),
        )))
        for _ in 0 ..< 90:
          w.step(dt)
        for h in handles:
          let idx = int(w.arena.denseIndex(h))
          check w.arena.sims[idx].pos.y > T(-2.0)
          check w.arena.sims[idx].pos.y < T(6.0)

      # 2. V-trough settling + ia < ib ordering (create dynamic BEFORE terrain too!)
      let trough = buildVTroughMesh[T]()
      var cfgV = defaultSolverConfig[T]()
      cfgV.enableSleeping = false
      var wV = initWorld[T](cfg = cfgV)
      let vBox = wV.createBody(defaultBodyDef[T](boxShape(vec3(T(0.4), T(0.4), T(0.4))), btDynamic, pos = vec3(T(0.1), T(1.2), T(0)), mass = T(1)))
      discard wV.createStaticTriMeshBody(trough) # ib > ia!
      for _ in 0 ..< 90:
        wV.step(dt)
      let vIdx = int(wV.arena.denseIndex(vBox))
      check abs(wV.arena.sims[vIdx].pos.x) < T(0.35)
      check wV.arena.sims[vIdx].pos.y > T(0.35)
      check wV.arena.sims[vIdx].pos.y < T(1.2)

      # 3. 100% bitwise FNV-1a determinism: serial step vs stepParallel(T=1, 2, 4, 8)
      proc runTerrainDet(nThreads: int): uint64 =
        var cfg = defaultSolverConfig[T]()
        cfg.enableSleeping = false
        var w = initWorld[T](cfg = cfg, initialBodyCap = 24)
        discard w.createHeightFieldBody(hf)
        discard w.createStaticTriMeshBody(trough, pos = vec3(T(15), T(0), T(0)))
        for i in 0 ..< 8:
          let gx = T(i mod 4) * T(1.2) - T(1.8)
          let gz = T(i div 4) * T(1.2) - T(0.6)
          discard w.createBody(defaultBodyDef[T](
            boxShape(vec3(T(0.3), T(0.3), T(0.3))),
            btDynamic,
            pos = vec3(gx, T(1.8), gz),
            mass = T(1),
          ))
        discard w.createBody(defaultBodyDef[T](
          boxShape(vec3(T(0.4), T(0.4), T(0.4))),
          btDynamic,
          pos = vec3(T(15.0), T(1.2), T(0)),
          mass = T(1),
        ))
        if nThreads == 0:
          for _ in 0 ..< 40:
            w.step(dt)
        else:
          var pool = initForkJoinPool(nThreads)
          var pCfg = defaultParallelWorldConfig()
          pCfg.minParallelPairs = 1
          pCfg.minParallelIslands = 1
          for _ in 0 ..< 40:
            w.stepParallel(dt, pool, pCfg)
          pool.shutdown()
        worldStateHash(w)

      let hSerial = runTerrainDet(0)
      for t in [1, 2, 4, 8]:
        check runTerrainDet(t) == hSerial

    test "S9-8: Parallel cloth_swept_ccd bitwise FNV-1a determinism across T=1, 2, 4, 8":
      var cfg = defaultSoftSolverConfig[T]()
      cfg.substeps = 4
      cfg.contactPasses = 1
      cfg.enableSweptCcd = true
      cfg.friction = T(0.4)
      let floorPl = [softPlane(vec3(T(0), T(1), T(0)), T(0))]
      let dt = T(1.0 / 60.0)

      proc runClothDet(nThreads: int): uint64 =
        let cm = clothGrid[T](12, 12, T(1.5), T(1.5), vec3(T(0), T(0.6), T(0)))
        var sb = initClothSoftBody(cm, T(0.5), T(0.0), T(1e-3), T(0.01))
        sb.pinVertex(0)
        sb.pinVertex(12)
        var pool = initForkJoinPool(nThreads)
        for _ in 0 ..< 10:
          stepSoftBodyParallel(sb, dt, pool, planes = floorPl, cfg = cfg, minParallelBucket = 16)
        pool.shutdown()
        hashSoftBody(sb)

      let h1 = runClothDet(1)
      for t in [2, 4, 8]:
        check runClothDet(t) == h1

runSlice9Suite[float32]("float32")
runSlice9Suite[float64]("float64")
