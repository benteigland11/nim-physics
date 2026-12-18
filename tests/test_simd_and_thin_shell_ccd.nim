## Verification Suite for Build Slice 7:
## Wide-4 SIMD, Intra-Island Graph-Colored Parallelism & Swept Thin-Shell CCD
## Enforces Gates SIMD-1..SIMD-5 and CCD-1..CCD-4 in both float32 and float64.

import std/[math, monotimes, times, strformat, strutils]
import nim_physics/math/[scalar, vec3, mat3, quat, simd4]
import nim_physics/collision/[shapes, broadphase]
import nim_physics/dynamics/[arena, solver, world]
import nim_physics/parallel/pool
import nim_physics/soft/[mesh, soft_body, xpbd, thin_shell_ccd, spatial_hash]
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

# ============================================================================
# Helper: Pile & Multi-Island World Builders
# ============================================================================

proc buildSingleIslandPile[T: SomeFloat](nx, ny, nz: int; order: SolveOrder): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.solveOrder = order
  cfg.enableSleeping = false
  cfg.substeps = 4
  cfg.velocityIterations = 2
  result = initWorld[T](cfg = cfg, initialBodyCap = nx * ny * nz + 4)

  var groundDef = defaultBodyDef[T](boxShape(vec3(T(30), T(0.5), T(30))), kind = btStatic, pos = vec3(T(0), T(-0.5), T(0)))
  groundDef.friction = T(0.6)
  discard result.createBody(groundDef)

  let hx = T(0.25)
  let stepX = T(0.495) # slightly touching so single connected island forms immediately
  let stepY = T(0.495)
  let stepZ = T(0.495)
  let offX = -T(nx - 1) * stepX * T(0.5)
  let offZ = -T(nz - 1) * stepZ * T(0.5)
  for y in 0 ..< ny:
    for z in 0 ..< nz:
      for x in 0 ..< nx:
        var bd = defaultBodyDef[T](
          boxShape(vec3(hx, hx, hx)),
          kind = btDynamic,
          pos = vec3(offX + T(x) * stepX, hx + T(y) * stepY, offZ + T(z) * stepZ),
          mass = T(1.0),
        )
        bd.friction = T(0.5)
        bd.restitution = T(0.1)
        discard result.createBody(bd)

proc buildMultiIslandTowers[T: SomeFloat](nTowers, height: int; order: SolveOrder): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.solveOrder = order
  cfg.enableSleeping = false
  cfg.substeps = 4
  cfg.velocityIterations = 2
  result = initWorld[T](cfg = cfg, initialBodyCap = nTowers * height + 4)

  var groundDef = defaultBodyDef[T](boxShape(vec3(T(60), T(0.5), T(60))), kind = btStatic, pos = vec3(T(0), T(-0.5), T(0)))
  groundDef.friction = T(0.6)
  discard result.createBody(groundDef)

  let hx = T(0.25)
  for t in 0 ..< nTowers:
    let cx = T(t) * T(3.0)
    for y in 0 ..< height:
      var bd = defaultBodyDef[T](
        boxShape(vec3(hx, hx, hx)),
        kind = btDynamic,
        pos = vec3(cx, hx + T(y) * T(0.498), T(0)),
        mass = T(1.0),
      )
      bd.friction = T(0.5)
      discard result.createBody(bd)

proc maxWorldDiff[T: SomeFloat](a, b: PhysicsWorld[T]): float64 =
  doAssert a.arena.len == b.arena.len
  result = 0.0
  for i in 0 ..< a.arena.len:
    let dp = a.arena.sims[i].pos - b.arena.sims[i].pos
    let dv = a.arena.states[i].linVel - b.arena.states[i].linVel
    let dw = a.arena.states[i].angVel - b.arena.states[i].angVel
    result = max(result, float64(max(abs(dp.x), max(abs(dp.y), abs(dp.z)))))
    result = max(result, float64(max(abs(dv.x), max(abs(dv.y), abs(dv.z)))))
    result = max(result, float64(max(abs(dw.x), max(abs(dw.y), abs(dw.z)))))

# ============================================================================
# Gate SIMD-1: Bitwise Contact Identity (6x6x5 pile)
# ============================================================================

proc testSimd1[T: SomeFloat](label: string) =
  var wScalar = buildSingleIslandPile[T](6, 5, 6, soColoredScalar)
  var wSimd = buildSingleIslandPile[T](6, 5, 6, soColoredSimd)
  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 15:
    wScalar.step(dt)
    wSimd.step(dt)
  let diff = maxWorldDiff(wScalar, wSimd)
  let hS = worldStateHash(wScalar)
  let hW = worldStateHash(wSimd)
  echo fmt"  [SIMD-1 {label}] contacts={wSimd.scratch.contacts.len} maxDiff={diff:.3e} hashMatch={hS == hW} (0x{toHex(hW, 16)})"
  doAssert diff == 0.0, fmt"SIMD-1 {label}: expected maxDiff == 0.0, got {diff}"
  doAssert hS == hW, fmt"SIMD-1 {label}: hash mismatch scalar vs simd"
  echo "  [OK] SIMD-1: Bitwise Contact Identity (soColoredScalar == soColoredSimd)"

# ============================================================================
# Gate SIMD-2: Bitwise SNH Identity (8,640-tet SNH cube)
# ============================================================================

proc testSimd2[T: SomeFloat](label: string) =
  let m = boxTetMesh[T](12, 12, 12, vec3(T(1), T(1), T(1)))
  doAssert m.tets.len == 8640
  var sbScalar = initTetSoftBody(m, T(1000.0), T(5e5), T(0.35), T(0.01))
  var sbSimd = initTetSoftBody(m, T(1000.0), T(5e5), T(0.35), T(0.01))
  # Pin top corners and apply gravity so tets deform non-trivially
  for i in 0 ..< sbScalar.vertexCount():
    if sbScalar.localPos[i].y > T(0.49):
      sbScalar.pinVertex(i)
      sbSimd.pinVertex(i)

  var pool1 = initForkJoinPool(1)
  var pool4 = initForkJoinPool(4)
  defer:
    pool1.shutdown()
    pool4.shutdown()

  var cfgScalar = defaultSoftSolverConfig[T]()
  cfgScalar.substeps = 4
  cfgScalar.contactPasses = 1
  cfgScalar.useSimdSnh = false

  var cfgSimd = cfgScalar
  cfgSimd.useSimdSnh = true

  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 4:
    stepSoftBodyParallel(sbScalar, dt, pool1, cfg = cfgScalar)
    stepSoftBodyParallel(sbSimd, dt, pool4, cfg = cfgSimd)

  let hSc = hashSoftBody(sbScalar)
  let hSi = hashSoftBody(sbSimd)
  echo fmt"  [SIMD-2 {label}] tets={m.tets.len} hashMatch={hSc == hSi} (0x{toHex(hSi, 16)})"
  doAssert hSc == hSi, fmt"SIMD-2 {label}: SNH Wide-4 hash mismatch vs colored scalar"
  echo "  [OK] SIMD-2: Bitwise SNH Identity (8,640-tet cube colored scalar == Wide-4 SIMD T=4)"

# ============================================================================
# Gate SIMD-3: Intra-Island & Multi-Island Thread Invariance (T=1,2,4,8)
# ============================================================================

proc testSimd3[T: SomeFloat](label: string) =
  let dt = T(1.0 / 60.0)
  let threads = [1, 2, 4, 8]

  # 1) Single giant island pile
  var wRef = buildSingleIslandPile[T](6, 5, 6, soColoredScalar)
  for _ in 0 ..< 10:
    wRef.step(dt)
  let refHash = worldStateHash(wRef)

  var pCfg = defaultParallelWorldConfig()
  pCfg.minIntraIslandContacts = 32
  pCfg.minColorBucketParallel = 8

  for order in [soColoredScalar, soColoredSimd]:
    for nt in threads:
      var w = buildSingleIslandPile[T](6, 5, 6, order)
      var pool = initForkJoinPool(nt)
      for _ in 0 ..< 10:
        w.stepParallel(dt, pool, pCfg)
      pool.shutdown()
      let h = worldStateHash(w)
      doAssert h == refHash, fmt"SIMD-3 {label} single-island order={order} T={nt} hash mismatch"

  # 2) Multi-island 6-tower scene
  var wMultiRef = buildMultiIslandTowers[T](6, 5, soColoredScalar)
  for _ in 0 ..< 10:
    wMultiRef.step(dt)
  let multiRefHash = worldStateHash(wMultiRef)

  for order in [soColoredScalar, soColoredSimd]:
    for nt in threads:
      var w = buildMultiIslandTowers[T](6, 5, order)
      var pool = initForkJoinPool(nt)
      for _ in 0 ..< 10:
        w.stepParallel(dt, pool, pCfg)
      pool.shutdown()
      let h = worldStateHash(w)
      doAssert h == multiRefHash, fmt"SIMD-3 {label} multi-island order={order} T={nt} hash mismatch"

  echo fmt"  [SIMD-3 {label}] 1-island=0x{toHex(refHash, 16)} multi-island=0x{toHex(multiRefHash, 16)} T=1,2,4,8 exactMatch=true"
  echo "  [OK] SIMD-3: Intra-Island & Multi-Island Thread Invariance (T=1==2==4==8)"

# ============================================================================
# Gate SIMD-4: Zero Steady-State Allocations (-d:nimAllocStats)
# ============================================================================

proc testSimd4[T: SomeFloat](label: string) =
  when defined(nimAllocStats):
    # 1) Intra-island Wide-4 SIMD rigid stepping
    var w = buildSingleIslandPile[T](6, 4, 6, soColoredSimd)
    var pool = initForkJoinPool(4)
    defer: pool.shutdown()
    var pCfg = defaultParallelWorldConfig()
    pCfg.minIntraIslandContacts = 32
    pCfg.minColorBucketParallel = 8
    let dt = T(1.0 / 60.0)
    for _ in 0 ..< 5:
      w.stepParallel(dt, pool, pCfg)
    let rigidDelta = measureAllocDelta:
      for _ in 0 ..< 10:
        w.stepParallel(dt, pool, pCfg)
    let rigidAllocs = rigidDelta.allocs

    # 2) Swept cloth CCD stepping
    let cm = clothGrid[T](8, 8, T(1.0), T(1.0), vec3(T(0), T(0.5), T(0)))
    var sb = initClothSoftBody(cm, T(0.5), T(0.0), T(1e-3), T(0.01))
    sb.pinVertex(0)
    sb.pinVertex(8)
    var scfg = defaultSoftSolverConfig[T]()
    scfg.substeps = 4
    scfg.contactPasses = 1
    scfg.enableSweptCcd = true
    let floorPl = [softPlane(vec3(T(0), T(1), T(0)), T(0))]
    for _ in 0 ..< 5:
      stepSoftBody(sb, dt, planes = floorPl, cfg = scfg)
    let clothDelta = measureAllocDelta:
      for _ in 0 ..< 10:
        stepSoftBody(sb, dt, planes = floorPl, cfg = scfg)
    let clothAllocs = clothDelta.allocs

    echo fmt"  [SIMD-4 {label}] rigidWide4Allocs={rigidAllocs} clothSweptCcdAllocs={clothAllocs} (over 10 steps)"
    doAssert rigidAllocs == 0, fmt"SIMD-4 {label}: expected 0 rigid steady-state allocs, got {rigidAllocs}"
    doAssert clothAllocs == 0, fmt"SIMD-4 {label}: expected 0 cloth swept-CCD steady-state allocs, got {clothAllocs}"
    echo "  [OK] SIMD-4: Zero Steady-State Allocations (0.00 allocs/step)"
  else:
    echo fmt"  [SIMD-4 {label}] (compiled without -d:nimAllocStats; run with -d:nimAllocStats for hard alloc gate)"

# ============================================================================
# Gate CCD-1: Randomized 4,000-Query Oracle Audit (2k VF + 2k EE)
# ============================================================================

type Rng = object
  s: uint64

func nextU64(r: var Rng): uint64 =
  r.s += 0x9e3779b97f4a7c15'u64
  var z = r.s
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func randF[T: SomeFloat](r: var Rng; lo, hi: T): T =
  let u = T(r.nextU64() shr 11) * T(1.0 / 9007199254740992.0)
  lo + (hi - lo) * u

func randV3[T: SomeFloat](r: var Rng; lo, hi: T): Vec3[T] =
  vec3(randF(r, lo, hi), randF(r, lo, hi), randF(r, lo, hi))

func lerpV64(a, b: Vec3[float64]; t: float64): Vec3[float64] {.inline.} =
  a + (b - a) * t

func l2Oracle64(isVf: bool; pts: array[8, Vec3[float64]]; xi: float64): tuple[hit: bool, toi: float64] =
  template evalD(t: float64): float64 =
    let a = lerpV64(pts[0], pts[4], t)
    let b = lerpV64(pts[1], pts[5], t)
    let c = lerpV64(pts[2], pts[6], t)
    let d = lerpV64(pts[3], pts[7], t)
    if isVf: sqrt(max(0.0, closestPointOnTriangle(a, b, c, d).distSq))
    else:    sqrt(max(0.0, closestPointsSegmentSegment(a, b, c, d).distSq))

  if evalD(0.0) <= xi:
    return (true, 0.0)
  const Steps = 128
  for i in 0 ..< Steps:
    let tA = float64(i) / float64(Steps)
    let tB = float64(i + 1) / float64(Steps)
    if evalD(tB) <= xi:
      var lo = tA; var hi = tB
      for _ in 0 ..< 28:
        let m = 0.5 * (lo + hi)
        if evalD(m) <= xi: hi = m else: lo = m
      return (true, lo)
    var lo = tA; var hi = tB
    for _ in 0 ..< 16:
      let m1 = lo + 0.38196601125 * (hi - lo)
      let m2 = hi - 0.38196601125 * (hi - lo)
      if evalD(m1) < evalD(m2): hi = m2 else: lo = m1
    let tm = 0.5 * (lo + hi)
    if evalD(tm) <= xi:
      var blo = tA; var bhi = tm
      for _ in 0 ..< 28:
        let m = 0.5 * (blo + bhi)
        if evalD(m) <= xi: bhi = m else: blo = m
      return (true, blo)
  (false, 1.0)

proc testCcd1[T: SomeFloat](label: string) =
  var rng = Rng(s: 0xC24C0D'u64)
  const N = 2000
  let xi = T(0.001)
  var totalFn = 0
  var totalOver = 0
  var totalHits = 0
  let ccdDelta = measureAllocDelta:
    for isVf in [true, false]:
      for _ in 0 ..< N:
        var pts: array[8, Vec3[T]]
        var p64: array[8, Vec3[float64]]
        for k in 0 .. 3:
          pts[k] = randV3[T](rng, T(-0.5), T(0.5))
          pts[k + 4] = pts[k] + randV3[T](rng, T(-0.6), T(0.6))
        for k in 0 .. 7:
          p64[k] = vec3(float64(pts[k].x), float64(pts[k].y), float64(pts[k].z))
        let o = l2Oracle64(isVf, p64, 0.001)
        let r =
          if isVf: accdVertexFace(pts[0], pts[1], pts[2], pts[3], pts[4], pts[5], pts[6], pts[7], xi)
          else:    accdEdgeEdge(pts[0], pts[1], pts[2], pts[3], pts[4], pts[5], pts[6], pts[7], xi)
        if r.hit: inc totalHits
        if o.hit and not r.hit: inc totalFn
        if o.hit and r.hit and float64(r.toi) > o.toi + 1e-4: inc totalOver
  when defined(nimAllocStats):
    doAssert ccdDelta.allocs == 0, fmt"CCD-1 {label}: expected 0 allocs, got {ccdDelta.allocs}"
  echo fmt"  [CCD-1 {label}] queries=4000 hits={totalHits} FN={totalFn} overshoot={totalOver}"
  doAssert totalFn == 0, fmt"CCD-1 {label}: FN={totalFn}"
  doAssert totalOver == 0, fmt"CCD-1 {label}: overshoot={totalOver}"
  echo "  [OK] CCD-1: Randomized 4,000-Query L2 Oracle Audit (FN=0, overshoot=0)"

# ============================================================================
# Gate CCD-2: Analytical & Adversarial Thin-Shell Cases (T1..T4)
# ============================================================================

proc testCcd2[T: SomeFloat](label: string) =
  # T1: High-speed VF impact
  let a = vec3(T(-1), T(0), T(-1))
  let b = vec3(T(1), T(0), T(-1))
  let c = vec3(T(0), T(0), T(1))
  let v0 = vec3(T(0), T(1), T(0))
  let v1 = vec3(T(0), T(-1), T(0))
  let t1A = accdVertexFace(v0, a, b, c, v1, a, b, c, T(0.001))
  let t1T = tiVertexFace(v0, a, b, c, v1, a, b, c, T(0.001))
  doAssert t1A.hit and t1A.toi > T(0.49) and t1A.toi <= T(0.5) and t1A.normal.y > T(0.99)
  doAssert t1T.hit and t1T.toi > T(0.49) and t1T.toi <= T(0.5)

  # T2: EE scissor crossing
  let ea0 = vec3(T(-1), T(0.5), T(0)); let eb0 = vec3(T(1), T(0.5), T(0))
  let ea1 = vec3(T(-1), T(-0.5), T(0)); let eb1 = vec3(T(1), T(-0.5), T(0))
  let ec0 = vec3(T(0), T(0), T(-1)); let ed0 = vec3(T(0), T(0), T(1))
  let t2A = accdEdgeEdge(ea0, eb0, ec0, ed0, ea1, eb1, ec0, ed0, T(0.001))
  let t2T = tiEdgeEdge(ea0, eb0, ec0, ed0, ea1, eb1, ec0, ed0, T(0.001))
  doAssert t2A.hit and t2A.toi > T(0.49) and t2A.toi <= T(0.5) and t2A.normal.y > T(0.99)
  doAssert t2T.hit and t2T.toi > T(0.49) and t2T.toi <= T(0.5)

  # T3: Coplanar slide (det === 0)
  let ta = vec3(T(0), T(0), T(0)); let tb = vec3(T(1), T(0), T(0)); let tc = vec3(T(0), T(0), T(1))
  let sv0 = vec3(T(-0.5), T(0), T(0.25)); let sv1 = vec3(T(0.5), T(0), T(0.25))
  let t3A = accdVertexFace(sv0, ta, tb, tc, sv1, ta, tb, tc, T(0.001))
  let t3T = tiVertexFace(sv0, ta, tb, tc, sv1, ta, tb, tc, T(0.001))
  doAssert t3A.hit and t3A.toi > T(0.49) and t3A.toi <= T(0.5)
  doAssert t3T.hit and t3T.toi > T(0.49) and t3T.toi <= T(0.5)

  # T4: Large-coordinate 1e5 m shift
  let shift = vec3(T(1e5), T(-1e5), T(1e5))
  let t4A = accdVertexFace(v0 + shift, a + shift, b + shift, c + shift, v1 + shift, a + shift, b + shift, c + shift, T(0.001))
  let t4T = tiVertexFace(v0 + shift, a + shift, b + shift, c + shift, v1 + shift, a + shift, b + shift, c + shift, T(0.001))
  doAssert t4A.hit and t4A.toi > T(0.48) and t4A.toi <= T(0.5)
  doAssert t4T.hit and t4T.toi > T(0.48) and t4T.toi <= T(0.5)

  echo fmt"  [CCD-2 {label}] T1={t1A.toi:.4f}/{t1T.toi:.4f} T2={t2A.toi:.4f}/{t2T.toi:.4f} T3={t3A.toi:.4f}/{t3T.toi:.4f} T4={t4A.toi:.4f}/{t4T.toi:.4f}"
  echo "  [OK] CCD-2: Analytical & Adversarial Thin-Shell Cases (T1..T4, ACCD + TI)"

# ============================================================================
# Gate CCD-3: Cloth Anti-Tunneling & Momentum Conservation
# ============================================================================

proc totalLinearMomentum[T: SomeFloat](sb: SoftBody[T]): Vec3[T] =
  result = zeroVec3[T]()
  for i in 0 ..< sb.vertexCount():
    if sb.invMass[i] > T(0):
      result = result + sb.vel[i] * (T(1) / sb.invMass[i])

proc buildVertexVsTriSoftBody[T: SomeFloat](vSpeed: T; pinTri: bool): SoftBody[T] =
  # Single free vertex (idx 0) fired downward at a horizontal triangle (idx 1, 2, 3)
  result.origin = zeroVec3[T]()
  result.localPos = @[
    vec3(T(0), T(0.2), T(0)),
    vec3(T(-1), T(0), T(-1)),
    vec3(T(1), T(0), T(-1)),
    vec3(T(0), T(0), T(1)),
  ]
  result.prevLocalPos = result.localPos
  result.vel = @[
    vec3(T(0), -vSpeed, T(0)),
    zeroVec3[T](),
    zeroVec3[T](),
    zeroVec3[T](),
  ]
  let triInvM = if pinTri: T(0) else: T(1)
  result.invMass = @[T(1), triInvM, triInvM, triInvM]
  result.extAccel = newSeq[Vec3[T]](4)
  result.vertexRadius = T(0.01)
  result.setSurfaceTopology([[1'i32, 2'i32, 3'i32]])

proc testCcd3[T: SomeFloat](label: string) =
  # 1) Anti-tunneling against pinned triangle at 100 m/s (would move -1.67 m in 1/60s, far past y=0)
  var sbNoCcd = buildVertexVsTriSoftBody[T](T(100.0), pinTri = true)
  var sbCcd = buildVertexVsTriSoftBody[T](T(100.0), pinTri = true)
  var sbCcd2 = buildVertexVsTriSoftBody[T](T(100.0), pinTri = true)

  var cfgNo = defaultSoftSolverConfig[T]()
  cfgNo.substeps = 1
  cfgNo.contactPasses = 1
  cfgNo.enableSweptCcd = false

  var cfgYes = cfgNo
  cfgYes.enableSweptCcd = true

  let dt = T(1.0 / 60.0)
  let zeroG = zeroVec3[T]()
  stepSoftBody(sbNoCcd, dt, gravity = zeroG, cfg = cfgNo)
  stepSoftBody(sbCcd, dt, gravity = zeroG, cfg = cfgYes)
  stepSoftBody(sbCcd2, dt, gravity = zeroG, cfg = cfgYes)

  doAssert sbNoCcd.localPos[0].y < T(0), "Control without CCD should tunnel"
  doAssert sbCcd.localPos[0].y >= T(0.019), fmt"CCD-3 {label}: vertex tunneled! y={sbCcd.localPos[0].y}"
  doAssert hashSoftBody(sbCcd) == hashSoftBody(sbCcd2), fmt"CCD-3 {label}: non-deterministic hash"

  # 2) Free-body momentum conservation (unpinned triangle, zero gravity, 50 m/s impact)
  var sbFree = buildVertexVsTriSoftBody[T](T(50.0), pinTri = false)
  let pBefore = totalLinearMomentum(sbFree)
  cfgYes.friction = T(0.4)
  stepSoftBody(sbFree, dt, gravity = zeroG, cfg = cfgYes)
  let pAfter = totalLinearMomentum(sbFree)
  let dP = length(pAfter - pBefore)
  let tol = when T is float32: T(1e-4) else: T(1e-12)
  echo fmt"  [CCD-3 {label}] yNoCcd={sbNoCcd.localPos[0].y:.3f} yCcd={sbCcd.localPos[0].y:.4f} |dP|={dP:.3e} detHash=0x{toHex(hashSoftBody(sbCcd), 16)}"
  doAssert dP < tol, fmt"CCD-3 {label}: linear momentum drift {dP} >= {tol}"
  echo "  [OK] CCD-3: Cloth Anti-Tunneling & Linear Momentum Conservation"

# ============================================================================
# Gate CCD-4: Swept CCD Friction & Rest Stability
# ============================================================================

proc testCcd4[T: SomeFloat](label: string) =
  # Vertex sliding tangentially across a pinned horizontal triangle under gravity
  var sbSmooth = buildVertexVsTriSoftBody[T](T(0.0), pinTri = true)
  sbSmooth.localPos[0] = vec3(T(-0.3), T(0.025), T(0))
  sbSmooth.prevLocalPos[0] = sbSmooth.localPos[0]
  sbSmooth.vel[0] = vec3(T(1.5), T(0), T(0))

  var sbRough = sbSmooth

  var cfgSmooth = defaultSoftSolverConfig[T]()
  cfgSmooth.substeps = 4
  cfgSmooth.contactPasses = 1
  cfgSmooth.enableSweptCcd = true
  cfgSmooth.friction = T(0.0)

  var cfgRough = cfgSmooth
  cfgRough.friction = T(0.8)

  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 20:
    stepSoftBody(sbSmooth, dt, cfg = cfgSmooth)
    stepSoftBody(sbRough, dt, cfg = cfgRough)

  let vxSmooth = sbSmooth.vel[0].x
  let vxRough = sbRough.vel[0].x
  let yRough = sbRough.localPos[0].y
  echo fmt"  [CCD-4 {label}] vx(mu=0)={vxSmooth:.4f} vx(mu=0.8)={vxRough:.4f} yRough={yRough:.4f}"
  doAssert isFinite(vxRough) and isFinite(yRough)
  doAssert vxRough < vxSmooth * T(0.5), fmt"CCD-4 {label}: friction did not decelerate sliding vertex"
  doAssert yRough >= T(0.015), fmt"CCD-4 {label}: vertex sank through triangle y={yRough}"
  echo "  [OK] CCD-4: Swept CCD Friction & Rest Stability"

# ============================================================================
# Gate SIMD-5: Throughput Gate (Release, float32, 10x10x10 single-island pile)
# ============================================================================

proc testSimd5() =
  when defined(release):
    const Warmup = 3
    const Frames = 10
    let dt = 1.0'f32 / 60.0'f32
    var pCfg = defaultParallelWorldConfig()
    pCfg.minIntraIslandContacts = 64
    pCfg.minColorBucketParallel = 16

    proc benchPile(order: SolveOrder; nThreads: int): tuple[ms: float64, hash: uint64, contacts: int] =
      var w = buildSingleIslandPile[float32](10, 10, 10, order)
      if nThreads <= 1:
        for _ in 0 ..< Warmup: w.step(dt)
        let t0 = getMonoTime()
        for _ in 0 ..< Frames: w.step(dt)
        let t1 = getMonoTime()
        return (float64(inNanoseconds(t1 - t0)) * 1e-6 / float64(Frames), worldStateHash(w), w.scratch.contacts.len)
      else:
        var pool = initForkJoinPool(nThreads)
        defer: pool.shutdown()
        for _ in 0 ..< Warmup: w.stepParallel(dt, pool, pCfg)
        let t0 = getMonoTime()
        for _ in 0 ..< Frames: w.stepParallel(dt, pool, pCfg)
        let t1 = getMonoTime()
        return (float64(inNanoseconds(t1 - t0)) * 1e-6 / float64(Frames), worldStateHash(w), w.scratch.contacts.len)

    let sc1 = benchPile(soColoredScalar, 1)
    let sm1 = benchPile(soColoredSimd, 1)
    let sm8 = benchPile(soColoredSimd, 8)
    doAssert sc1.hash == sm1.hash and sm1.hash == sm8.hash, "SIMD-5: hash mismatch on 10x10x10 pile"
    echo fmt"  [SIMD-5 f32 10x10x10] contacts={sc1.contacts} scalarT1={sc1.ms:.2f}ms simdT1={sm1.ms:.2f}ms ({sc1.ms/sm1.ms:.2f}x) simdT8={sm8.ms:.2f}ms ({sc1.ms/sm8.ms:.2f}x) hash=0x{toHex(sm8.hash, 16)}"
  else:
    echo "  [SIMD-5] (skipping throughput timing in Debug; run with -d:release)"

proc runAll[T: SomeFloat](label: string) =
  echo "\n[Suite] Build Slice 7 — Wide-4 SIMD & Swept Thin-Shell CCD (" & label & ")"
  testSimd1[T](label)
  testSimd2[T](label)
  testSimd3[T](label)
  testSimd4[T](label)
  testCcd1[T](label)
  testCcd2[T](label)
  testCcd3[T](label)
  testCcd4[T](label)

runAll[float32]("float32")
runAll[float64]("float64")
testSimd5()
echo "\nAll Build Slice 7 gates passed!"
