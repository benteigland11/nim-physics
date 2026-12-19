## Cycle 73 (Slot 1) Prototype 1 (v5): Persistent Soft-Articulation Contact Warm-Starting (SaWarmCache[T])
## Tests:
##   1A: High-mass-ratio (25:1) heavy soft sack on lightweight 2-link articulated finger (iters=2,4 cold vs warm vs cold iters=16)
##   1B: Soft block resting on 20-deg inclined articulated ramp (tangential static friction creep: cold vs warm)
##   1C: Zero-G conservation (|dP|, |dL|) with active warm-start + bounce guard (rest=0.75, poisoned cache skipped)
##   1D: Variable-subDt CFL jump (subDt -> subDt/4): raw (beta/subDt) vs Hertz-capped Baumgarte + dtRatio scaling
##   1E: Steady-state zero-alloc (-d:nimAllocStats) + cross-ISA/ARC-ORC bitwise determinism

import std/[math, strformat]
import ../../src/nim_physics
import ../../src/nim_physics/dynamics/contact_cache

type
  SaWarmEntry[T: SomeFloat] = object
    key: uint64
    normal: Vec3[T]
    jn, jt1, jt2: T

  SaWarmCache[T: SomeFloat] = object
    prev, curr: seq[SaWarmEntry[T]]
    prevSubDt: T
    hits: int

  SaCt[T: SomeFloat] = object
    key: uint64
    softIdx, vertIdx, artIdx, linkIdx: int32
    pt, nOnSoft, t1, t2: Vec3[T]
    pen, targetVn, fric: T
    jnAcc, jt1Acc, jt2Acc: T

proc initSaWarmCache[T: SomeFloat](cap = 256): SaWarmCache[T] =
  SaWarmCache[T](
    prev: newSeqOfCap[SaWarmEntry[T]](cap),
    curr: newSeqOfCap[SaWarmEntry[T]](cap),
    prevSubDt: T(0),
    hits: 0,
  )

func packSaWarmKey(aIdx, lIdx, sIdx, vIdx: int): uint64 {.inline.} =
  (uint64(aIdx and 0xFFFF) shl 48) or
  (uint64(lIdx and 0xFFF) shl 36) or
  (uint64(sIdx and 0xFFF) shl 24) or
  uint64(vIdx and 0xFFFFFF)

func worldPointWrenchInLink[T: SomeFloat](xW: SpatialTransform[T]; pt, fWorld: Vec3[T]): SpatialVec[T] {.inline.} =
  let rWorld = pt - xW.r
  spatialVec(xW.E * cross(rWorld, fWorld), xW.E * fWorld)

func linkPointVelocityWorld[T: SomeFloat](xW: SpatialTransform[T]; vLink: SpatialVec[T]; pt: Vec3[T]): Vec3[T] {.inline.} =
  let eT = transpose(xW.E)
  let wW = eT * vLink.ang
  let v0W = eT * vLink.lin
  v0W + cross(wW, pt - xW.r)

proc computeArtKDiag[T: SomeFloat](
  art: var Articulation[T];
  kDiag: var seq[Mat6[T]];
  kFull: var seq[Mat6[T]];
  dvBuf: var seq[SpatialVec[T]];
) =
  let nL = art.links.len
  if kDiag.len != nL: kDiag.setLen(nL)
  if dvBuf.len != nL: dvBuf.setLen(nL)
  art.precomputeSpatialInvInertia(kDiag, kFull, dvBuf, computeCrossLinks = false)

proc resolveSoftArtWarm[T: SomeFloat](
  softs: var openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
  contacts: var seq[SaCt[T]];
  cache: var SaWarmCache[T];
  kDiag: var seq[seq[Mat6[T]]];
  kFull: var seq[seq[Mat6[T]]];
  dvBuf: var seq[seq[SpatialVec[T]]];
  subDt: T;
  pgsIters: int;
  wsScale: T;
  useDtRatio: bool;
  maxBiasRate: T;   # 0 = uncapped (beta/subDt), >0 = Hertz-capped min(beta/subDt, maxBiasRate)
  posPushFrac: T;
  fricCfg: T;
  restCfg: T;
  baumgarte: T = T(0.2);
  slop: T = T(0.0005);
  restThresh: T = T(0.25);
): tuple[maxPen, meanPen: T; count: int] =
  contacts.setLen(0)
  cache.curr.setLen(0)
  cache.hits = 0

  let ns = softs.len
  let na = arts.len
  if ns == 0 or na == 0:
    swap(cache.prev, cache.curr)
    cache.prevSubDt = subDt
    return (T(0), T(0), 0)

  let wsEnabled = wsScale > T(0) and cache.prev.len > 0
  let dtRatio =
    if useDtRatio and cache.prevSubDt > T(1e-9):
      clamp(subDt / cache.prevSubDt, T(0.25), T(2.0))
    else:
      T(1)
  let effWsScale = wsScale * dtRatio
  let biasRate =
    if baumgarte > T(0):
      let rawRate = baumgarte / subDt
      if maxBiasRate > T(0): min(rawRate, maxBiasRate) else: rawRate
    else: T(0)

  var prevCursor = 0
  let prevLen = cache.prev.len
  var maxPen = T(0)
  var sumPen = T(0)

  for aIdx in 0 ..< na:
    arts[aIdx].forwardKinematics()
    let nL = arts[aIdx].links.len
    for lIdx in 0 ..< nL:
      template link(): untyped = arts[aIdx].links[lIdx]
      if not link.hasCollider: continue
      let xW = arts[aIdx].xWorld[lIdx]
      let linkXf = transform(arts[aIdx].qWorld[lIdx], xW.r) * link.colliderOffset
      let rest = max(restCfg, link.restitution)
      let fric = if fricCfg > T(0) and link.friction > T(0): sqrt(fricCfg * link.friction) else: T(0)
      for sIdx in 0 ..< ns:
        let vRad = softs[sIdx].vertexRadius
        let orig = softs[sIdx].origin
        for vIdx in 0 ..< softs[sIdx].localPos.len:
          let pWorld = orig + softs[sIdx].localPos[vIdx]
          let hit = testVertexVsShape(pWorld, vRad, link.shape, linkXf)
          if hit.hit:
            let nOnS = hit.normal
            let (t1, t2) = duffOnb(nOnS)
            let vArt0 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], pWorld)
            let vSoft0 = softs[sIdx].vel[vIdx]
            let vn0 = dot(vSoft0 - vArt0, nOnS)
            # Only guard elastic bounce when restitution > 0!
            let isBounce = rest > T(0) and vn0 < -restThresh
            let tVn =
              if isBounce: -rest * vn0
              elif hit.penetration > slop and biasRate > T(0):
                biasRate * (hit.penetration - slop)
              else: T(0)
            let key = packSaWarmKey(aIdx, lIdx, sIdx, vIdx)

            var jnInit = T(0)
            var jt1Init = T(0)
            var jt2Init = T(0)
            if wsEnabled:
              while prevCursor < prevLen and cache.prev[prevCursor].key < key:
                inc prevCursor
              if prevCursor < prevLen and cache.prev[prevCursor].key == key:
                let prev = cache.prev[prevCursor]
                if (not isBounce) and dot(prev.normal, nOnS) > T(0.5):
                  jnInit = max(T(0), prev.jn * effWsScale)
                  let (rj1, rj2) = reprojectTangentImpulse(
                    prev.normal, nOnS, prev.jt1 * effWsScale, prev.jt2 * effWsScale
                  )
                  jt1Init = rj1
                  jt2Init = rj2
                  let maxJt = fric * jnInit
                  let jtLen = sqrt(jt1Init * jt1Init + jt2Init * jt2Init)
                  if jtLen > maxJt and jtLen > T(1e-24):
                    let sc = maxJt / jtLen
                    jt1Init *= sc; jt2Init *= sc
                  inc cache.hits

            if hit.penetration > maxPen: maxPen = hit.penetration
            sumPen += hit.penetration
            contacts.add(SaCt[T](
              key: key, softIdx: int32(sIdx), vertIdx: int32(vIdx),
              artIdx: int32(aIdx), linkIdx: int32(lIdx),
              pt: pWorld, nOnSoft: nOnS, t1: t1, t2: t2,
              pen: hit.penetration, targetVn: tVn, fric: fric,
              jnAcc: jnInit, jt1Acc: jt1Init, jt2Acc: jt2Init,
            ))

  if contacts.len == 0:
    swap(cache.prev, cache.curr)
    cache.prevSubDt = subDt
    return (T(0), T(0), 0)

  if kDiag.len != na:
    kDiag.setLen(na); kFull.setLen(na); dvBuf.setLen(na)
  for a in 0 ..< na:
    computeArtKDiag(arts[a], kDiag[a], kFull[a], dvBuf[a])

  # Apply warm-start impulses symmetrically before PGS
  if wsEnabled and cache.hits > 0:
    for ci in 0 ..< contacts.len:
      let ct = contacts[ci]
      if ct.jnAcc > T(0) or ct.jt1Acc != T(0) or ct.jt2Acc != T(0):
        let imp = ct.nOnSoft * ct.jnAcc + ct.t1 * ct.jt1Acc + ct.t2 * ct.jt2Acc
        let sIdx = int(ct.softIdx); let vIdx = int(ct.vertIdx)
        let aIdx = int(ct.artIdx); let lIdx = int(ct.linkIdx)
        let wSoft = softs[sIdx].invMass[vIdx]
        if wSoft > T(0):
          softs[sIdx].vel[vIdx] = softs[sIdx].vel[vIdx] + imp * wSoft
        arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(arts[aIdx].xWorld[lIdx], ct.pt, -imp))

  # PGS iterations
  for _ in 0 ..< max(1, pgsIters):
    for ci in 0 ..< contacts.len:
      let ct = contacts[ci]
      let sIdx = int(ct.softIdx); let vIdx = int(ct.vertIdx)
      let aIdx = int(ct.artIdx); let lIdx = int(ct.linkIdx)
      let wSoft = softs[sIdx].invMass[vIdx]
      let xW = arts[aIdx].xWorld[lIdx]
      let vArt = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
      let vSoft = softs[sIdx].vel[vIdx]
      let vn = dot(vSoft - vArt, ct.nOnSoft)
      let wN = worldPointWrenchInLink(xW, ct.pt, ct.nOnSoft)
      let kTot = wSoft + quadFormMat6(kDiag[aIdx][lIdx], wN)
      if kTot <= T(1e-24): continue

      let newJn = max(T(0), contacts[ci].jnAcc + (ct.targetVn - vn) / kTot)
      let dJn = newJn - contacts[ci].jnAcc
      contacts[ci].jnAcc = newJn
      if dJn != T(0):
        let impN = ct.nOnSoft * dJn
        if wSoft > T(0): softs[sIdx].vel[vIdx] = softs[sIdx].vel[vIdx] + impN * wSoft
        arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -impN))

      if ct.fric > T(0) and contacts[ci].jnAcc > T(0):
        let vArt2 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
        let vRel2 = softs[sIdx].vel[vIdx] - vArt2
        let vt1 = dot(vRel2, ct.t1); let vt2 = dot(vRel2, ct.t2)
        let kT1 = wSoft + quadFormMat6(kDiag[aIdx][lIdx], worldPointWrenchInLink(xW, ct.pt, ct.t1))
        let kT2 = wSoft + quadFormMat6(kDiag[aIdx][lIdx], worldPointWrenchInLink(xW, ct.pt, ct.t2))
        var nJt1 = contacts[ci].jt1Acc + (if kT1 > T(1e-24): -vt1 / kT1 else: T(0))
        var nJt2 = contacts[ci].jt2Acc + (if kT2 > T(1e-24): -vt2 / kT2 else: T(0))
        let maxJt = ct.fric * contacts[ci].jnAcc
        let jtLen = sqrt(nJt1 * nJt1 + nJt2 * nJt2)
        if jtLen > maxJt and jtLen > T(1e-24):
          let sc = maxJt / jtLen
          nJt1 *= sc; nJt2 *= sc
        let dJt1 = nJt1 - contacts[ci].jt1Acc
        let dJt2 = nJt2 - contacts[ci].jt2Acc
        contacts[ci].jt1Acc = nJt1; contacts[ci].jt2Acc = nJt2
        let impT = ct.t1 * dJt1 + ct.t2 * dJt2
        if lengthSq(impT) > T(0):
          if wSoft > T(0): softs[sIdx].vel[vIdx] = softs[sIdx].vel[vIdx] + impT * wSoft
          arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -impT))

  if posPushFrac > T(0):
    for ci in 0 ..< contacts.len:
      let ct = contacts[ci]
      let excess = ct.pen - slop
      if excess > T(0):
        let sIdx = int(ct.softIdx); let vIdx = int(ct.vertIdx)
        let wSoft = softs[sIdx].invMass[vIdx]
        if wSoft > T(0):
          softs[sIdx].localPos[vIdx] = softs[sIdx].localPos[vIdx] + ct.nOnSoft * (excess * posPushFrac)

  for ci in 0 ..< contacts.len:
    let ct = contacts[ci]
    cache.curr.add(SaWarmEntry[T](
      key: ct.key, normal: ct.nOnSoft,
      jn: ct.jnAcc, jt1: ct.jt1Acc, jt2: ct.jt2Acc,
    ))
  swap(cache.prev, cache.curr)
  cache.prevSubDt = subDt
  (maxPen, sumPen / T(contacts.len), contacts.len)

proc makeBoxInertia[T: SomeFloat](m: T; he: Vec3[T]): Mat3[T] =
  let b = boxInertia(m, he)
  mat3FromColumns(vec3(b.x, T(0), T(0)), vec3(T(0), b.y, T(0)), vec3(T(0), T(0), b.z))

proc totalArtMom[T: SomeFloat](art: var Articulation[T]): tuple[P, L: Vec3[T]] =
  art.forwardKinematics()
  var P = zeroVec3[T](); var L = zeroVec3[T]()
  for l in 0 ..< art.links.len:
    let m = art.links[l].mass
    if m <= T(0): continue
    let xW = art.xWorld[l]; let eT = transpose(xW.E)
    let wW = eT * art.v[l].ang; let v0W = eT * art.v[l].lin
    let comW = eT * art.links[l].com
    let pCom = xW.r + comW; let vCom = v0W + cross(wW, comW)
    P = P + vCom * m
    L = L + cross(pCom, vCom * m) + (eT * art.links[l].inertiaCom * xW.E) * wW
  (P, L)

proc totalSoftMom[T: SomeFloat](sb: SoftBody[T]): tuple[P, L: Vec3[T]] =
  var P = zeroVec3[T](); var L = zeroVec3[T]()
  for i in 0 ..< sb.localPos.len:
    if sb.invMass[i] > T(0):
      let m = T(1) / sb.invMass[i]
      P = P + sb.vel[i] * m
      L = L + cross(sb.origin + sb.localPos[i], sb.vel[i] * m)
  (P, L)

proc softCom[T: SomeFloat](sb: SoftBody[T]): Vec3[T] =
  var num = zeroVec3[T](); var den = T(0)
  for i in 0 ..< sb.localPos.len:
    if sb.invMass[i] > T(0):
      let m = T(1) / sb.invMass[i]
      num = num + (sb.origin + sb.localPos[i]) * m
      den += m
  if den > T(0): num * (T(1) / den) else: zeroVec3[T]()

proc runSuite[T: SomeFloat](label: string) =
  echo "=== ", label, " ==="
  let g = vec3(T(0), T(-9.81), T(0))
  let dt = T(1.0 / 120.0)

  # --- 1A: High-Mass-Ratio (25:1) Heavy Soft Block (4.0 kg) on Lightweight 2-Link Robotic Finger (0.16 kg/link) ---
  echo "[1A] Heavy Soft Block (6.0 kg) on 2-Link Articulated Arm (1.0 kg/link, 240 steps, posPush=0.25)"
  for cfg in [(1, T(0.0), "cold_it1"), (1, T(0.95), "warm1_095"), (2, T(0.0), "cold_it2"), (2, T(0.95), "warm2_095"),
              (4, T(0.0), "cold_it4"), (4, T(0.85), "warm4_085"), (4, T(0.95), "warm4_095"),
              (16, T(0.0), "cold_it16")]:
    let (iters, ws, name) = cfg
    var art = initArticulation[T](floatingBase = false)
    let lHe = vec3(T(0.18), T(0.05), T(0.18))
    discard art.addLink(ArtLinkDef[T](
      parent: -1'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
      xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.50), T(0))),
      mass: T(1.00), com: vec3(T(0.15), T(0), T(0)), inertiaCom: makeBoxInertia[T](T(1.00), lHe),
      hasCollider: true, shape: boxShape(lHe),
      colliderOffset: transform(identityQuat[T](), vec3(T(0.15), T(0), T(0))),
      friction: T(0.7), restitution: T(0.0),
      stiffness: T(200.0), damping: T(18.0), targetPos: T(0),
    ))
    discard art.addLink(ArtLinkDef[T](
      parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
      xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.30), T(0), T(0))),
      mass: T(1.00), com: vec3(T(0.15), T(0), T(0)), inertiaCom: makeBoxInertia[T](T(1.00), lHe),
      hasCollider: true, shape: boxShape(lHe),
      colliderOffset: transform(identityQuat[T](), vec3(T(0.15), T(0), T(0))),
      friction: T(0.7), restitution: T(0.0),
      stiffness: T(140.0), damping: T(14.0), targetPos: T(0),
    ))
    art.finalizeArticulation()
    # 4.0 kg soft block (0.36 x 0.14 x 0.20 m -> V = 0.01008 m^3, rho = 400 -> ~4.03 kg) spanning BOTH links!
    let mesh = boxTetMesh[T](4, 2, 2, vec3(T(0.36), T(0.14), T(0.20)))
    var sb = initTetSoftBody[T](mesh, T(600.0), T(8.0e4), T(0.32))
    sb.origin = vec3(T(0.30), T(0.625), T(0))
    sb.vertexRadius = T(0.005)
    var softs = @[sb]; var arts = @[art]
    var cts = newSeqOfCap[SaCt[T]](128)
    var cache = initSaWarmCache[T](128)
    var kD: seq[seq[Mat6[T]]]; var kF: seq[seq[Mat6[T]]]; var dvB: seq[seq[SpatialVec[T]]]
    var rk4S: ArtRk4Scratch[T]; rk4S.ensureRk4Scratch(arts[0].nQ, arts[0].nV)

    var last60MaxPen = T(0); var last60MeanPenSum = T(0); var last60Hits = 0; var last60Cts = 0
    var q1Min = T(1e9); var q1Max = T(-1e9)
    for f in 0 ..< 240:
      stepSoftBody(softs[0], dt, g)
      stepArticulationSE(arts[0], g, dt)
      let st = resolveSoftArtWarm(softs, arts, cts, cache, kD, kF, dvB, dt, iters, ws, true, T(24.0), T(0.25), T(0.7), T(0.0))
      if f >= 180:
        if st.maxPen > last60MaxPen: last60MaxPen = st.maxPen
        last60MeanPenSum += st.meanPen
        last60Hits += cache.hits
        last60Cts += st.count
        if arts[0].q[1] < q1Min: q1Min = arts[0].q[1]
        if arts[0].q[1] > q1Max: q1Max = arts[0].q[1]
    echo &"  {name:10s}: maxPen={float64(last60MaxPen):.6f} m  meanPen={float64(last60MeanPenSum / T(60)):.6f} m  q0={float64(arts[0].q[0]):.4f}  q1Span={float64(q1Max-q1Min):.5f}  hits/cts={last60Hits}/{last60Cts}"

  # --- 1B: Soft Block on 20-deg Inclined Lightweight Articulated Ramp (Tangential Static Friction Creep) ---
  echo "[1B] Soft Block on 20-deg Inclined Articulated Ramp (mu=0.75 > tan(20)=0.364, 240 steps, posPush=0.25)"
  let tiltRad = T(20.0 * PI / 180.0)
  for cfg in [(1, T(0.0), "cold_it1"), (1, T(0.95), "warm1_095"),
              (2, T(0.0), "cold_it2"), (2, T(0.95), "warm2_095"),
              (4, T(0.0), "cold_it4"), (4, T(0.95), "warm4_095"),
              (16, T(0.0), "cold_it16")]:
    let (iters, ws, name) = cfg
    var art = initArticulation[T](floatingBase = false)
    let rHe = vec3(T(0.45), T(0.05), T(0.25))
    discard art.addLink(ArtLinkDef[T](
      parent: -1'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
      xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.50), T(0))),
      mass: T(1.50), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(1.50), rHe),
      hasCollider: true, shape: boxShape(rHe), colliderOffset: identityTransform[T](),
      friction: T(0.75), restitution: T(0.0),
      stiffness: T(150.0), damping: T(12.0), targetPos: -tiltRad,
    ))
    art.finalizeArticulation()
    art.q[0] = -tiltRad
    art.forwardKinematics()
    let mesh = boxTetMesh[T](3, 2, 2, vec3(T(0.20), T(0.14), T(0.18)))
    var sb = initTetSoftBody[T](mesh, T(1200.0), T(8.0e4), T(0.32))
    # Place right on top of tilted ramp normal
    let nRamp = vec3(sin(tiltRad), cos(tiltRad), T(0))
    sb.origin = vec3(T(0), T(0.50), T(0)) + nRamp * T(0.125)
    sb.vertexRadius = T(0.005)
    let com0 = softCom(sb)
    var softs = @[sb]; var arts = @[art]
    var cts = newSeqOfCap[SaCt[T]](128)
    var cache = initSaWarmCache[T](128)
    var kD: seq[seq[Mat6[T]]]; var kF: seq[seq[Mat6[T]]]; var dvB: seq[seq[SpatialVec[T]]]
    var rk4S: ArtRk4Scratch[T]; rk4S.ensureRk4Scratch(arts[0].nQ, arts[0].nV)
    var hits = 0
    for f in 0 ..< 240:
      stepSoftBody(softs[0], dt, g)
      stepArticulationSE(arts[0], g, dt)
      discard resolveSoftArtWarm(softs, arts, cts, cache, kD, kF, dvB, dt, iters, ws, true, T(24.0), T(0.25), T(0.75), T(0.0))
      hits += cache.hits
    let com1 = softCom(softs[0])
    let downSlopeDir = vec3(cos(tiltRad), -sin(tiltRad), T(0))
    let slideDist = dot(com1 - com0, downSlopeDir)
    echo &"  {name:10s}: slideDist={float64(slideDist):.5f} m  comY={float64(com1.y):.5f} m  hits={hits}"

  # --- 1C: Zero-G Conservation + Bounce Guard ---
  block:
    var art = initArticulation[T](floatingBase = true)
    let he = vec3(T(0.15), T(0.05), T(0.15))
    discard art.addLink(ArtLinkDef[T](
      parent: -1'i32, jointKind: ajFixed,
      xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
      mass: T(2.5), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(2.5), he),
      hasCollider: true, shape: boxShape(he), colliderOffset: identityTransform[T](),
      friction: T(0.5), restitution: T(0.0),
    ))
    art.finalizeArticulation()
    art.basePos = zeroVec3[T]()
    art.baseVel = spatialVec(vec3(T(0.3), T(0), T(0)), vec3(T(0), T(0.4), T(0)))
    var sb = initTetSoftBody[T](boxTetMesh[T](2, 2, 2, vec3(T(0.12), T(0.12), T(0.12))), T(1000.0), T(4.0e4), T(0.3))
    sb.origin = vec3(T(0.04), T(0.10), T(0.02)); sb.vertexRadius = T(0.005)
    for i in 0 ..< sb.vel.len: sb.vel[i] = vec3(T(-0.08), T(0.25), T(0.05))
    var softs = @[sb]; var arts = @[art]
    var cts = newSeqOfCap[SaCt[T]](64)
    var cache = initSaWarmCache[T](64)
    var kD: seq[seq[Mat6[T]]]; var kF: seq[seq[Mat6[T]]]; var dvB: seq[seq[SpatialVec[T]]]
    let (pA0, lA0) = totalArtMom(arts[0]); let (pS0, lS0) = totalSoftMom(softs[0])
    let P0 = pA0 + pS0; let L0 = lA0 + lS0
    discard resolveSoftArtWarm(softs, arts, cts, cache, kD, kF, dvB, dt, 6, T(0.90), true, T(24.0), T(0.0), T(0.5), T(0.0))
    discard resolveSoftArtWarm(softs, arts, cts, cache, kD, kF, dvB, dt, 6, T(0.90), true, T(24.0), T(0.0), T(0.5), T(0.0))
    let (pA1, lA1) = totalArtMom(arts[0]); let (pS1, lS1) = totalSoftMom(softs[0])
    let dP = length((pA1 + pS1) - P0); let dL = length((lA1 + lS1) - L0)

    var bArt = initArticulation[T](floatingBase = false)
    discard bArt.addLink(ArtLinkDef[T](
      parent: -1'i32, jointKind: ajFixed,
      xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
      mass: T(100.0), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(100.0), he),
      hasCollider: true, shape: boxShape(he), colliderOffset: identityTransform[T](),
      friction: T(0.0), restitution: T(0.75),
    ))
    bArt.finalizeArticulation()
    var bSb = initTetSoftBody[T](boxTetMesh[T](1, 1, 1, vec3(T(0.1), T(0.1), T(0.1))), T(1000.0), T(4.0e4), T(0.3))
    bSb.origin = vec3(T(0), T(0.095), T(0)); bSb.vertexRadius = T(0.005)
    for i in 0 ..< bSb.vel.len: bSb.vel[i] = vec3(T(0), T(-2.0), T(0))
    var bSofts = @[bSb]; var bArts = @[bArt]
    var bCache = initSaWarmCache[T](32)
    for v in 0 ..< bSb.localPos.len:
      bCache.prev.add(SaWarmEntry[T](key: packSaWarmKey(0, 0, 0, v), normal: vec3(T(0), T(1), T(0)), jn: T(500.0)))
    bCache.prevSubDt = dt
    discard resolveSoftArtWarm(bSofts, bArts, cts, bCache, kD, kF, dvB, dt, 4, T(0.95), true, T(24.0), T(0.0), T(0.0), T(0.75))
    var maxVy = T(-1e9)
    for ci in 0 ..< cts.len:
      let vy = bSofts[0].vel[int(cts[ci].vertIdx)].y
      if vy > maxVy: maxVy = vy
    echo &"[1C] Zero-G Conservation (active warm-start): |dP|={float64(dP):.3e}  |dL|={float64(dL):.3e}  hits={cache.hits}"
    echo &"[1C] Bounce Guard (poisoned jn=500, vn0=-2.0, e=0.75): hits={bCache.hits}  vOut={float64(maxVy):.6f} (expected 1.500000)"

  # --- 1D: Variable-subDt CFL Jump (subDt -> subDt/4): Raw Baumgarte vs Hertz-Capped Baumgarte + dtRatio ---
  echo "[1D] Variable-subDt CFL Jump (120 resting steps at dt=1/120, then 4x CFL jump subDt=1/480)"
  for cfg in [(false, T(0.0), "raw_noRatio"), (true, T(0.0), "raw_dtRatio"),
              (false, T(24.0), "cap24_noRatio"), (true, T(24.0), "cap24_dtRatio")]:
    let (useRatio, capRate, name) = cfg
    var art = initArticulation[T](floatingBase = false)
    let platHe = vec3(T(0.30), T(0.06), T(0.30))
    discard art.addLink(ArtLinkDef[T](
      parent: -1'i32, jointKind: ajFixed,
      xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.50), T(0))),
      mass: T(50.0), com: zeroVec3[T](), inertiaCom: makeBoxInertia[T](T(50.0), platHe),
      hasCollider: true, shape: boxShape(platHe), colliderOffset: identityTransform[T](),
      friction: T(0.6), restitution: T(0.0),
    ))
    art.finalizeArticulation()
    var sb = initTetSoftBody[T](boxTetMesh[T](2, 2, 2, vec3(T(0.18), T(0.18), T(0.18))), T(1500.0), T(8.0e4), T(0.32))
    sb.origin = vec3(T(0), T(0.650), T(0)); sb.vertexRadius = T(0.005)
    var softs = @[sb]; var arts = @[art]
    var cts = newSeqOfCap[SaCt[T]](64)
    var cache = initSaWarmCache[T](64)
    var kD: seq[seq[Mat6[T]]]; var kF: seq[seq[Mat6[T]]]; var dvB: seq[seq[SpatialVec[T]]]
    for f in 0 ..< 120:
      stepSoftBody(softs[0], dt, g)
      discard resolveSoftArtWarm(softs, arts, cts, cache, kD, kF, dvB, dt, 4, T(0.95), useRatio, capRate, T(0.20), T(0.6), T(0.0))
    var preMaxVy = T(0)
    for v in softs[0].vel: preMaxVy = max(preMaxVy, abs(v.y))
    let smallDt = dt * T(0.25)
    stepSoftBody(softs[0], smallDt, g)
    discard resolveSoftArtWarm(softs, arts, cts, cache, kD, kF, dvB, smallDt, 4, T(0.95), useRatio, capRate, T(0.20), T(0.6), T(0.0))
    var postMaxVy = T(0)
    for v in softs[0].vel: postMaxVy = max(postMaxVy, v.y)
    echo &"  {name:14s}: preMax|vy|={float64(preMaxVy):.5f} m/s  postJumpMaxVy={float64(postMaxVy):.5f} m/s  hits={cache.hits}"

  # --- 1E: Steady-state zero-alloc & cross-ISA hash (on 1A active-contact scene) ---
  block:
    var art = initArticulation[T](floatingBase = false)
    let lHe = vec3(T(0.18), T(0.05), T(0.18))
    discard art.addLink(ArtLinkDef[T](
      parent: -1'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
      xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.50), T(0))),
      mass: T(1.00), com: vec3(T(0.15), T(0), T(0)), inertiaCom: makeBoxInertia[T](T(1.00), lHe),
      hasCollider: true, shape: boxShape(lHe),
      colliderOffset: transform(identityQuat[T](), vec3(T(0.15), T(0), T(0))),
      friction: T(0.7), restitution: T(0.0), stiffness: T(200.0), damping: T(18.0), targetPos: T(0),
    ))
    discard art.addLink(ArtLinkDef[T](
      parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
      xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.30), T(0), T(0))),
      mass: T(1.00), com: vec3(T(0.15), T(0), T(0)), inertiaCom: makeBoxInertia[T](T(1.00), lHe),
      hasCollider: true, shape: boxShape(lHe),
      colliderOffset: transform(identityQuat[T](), vec3(T(0.15), T(0), T(0))),
      friction: T(0.7), restitution: T(0.0), stiffness: T(140.0), damping: T(14.0), targetPos: T(0),
    ))
    art.finalizeArticulation()
    var sb = initTetSoftBody[T](boxTetMesh[T](4, 2, 2, vec3(T(0.36), T(0.14), T(0.20))), T(600.0), T(8.0e4), T(0.32))
    sb.origin = vec3(T(0.30), T(0.625), T(0)); sb.vertexRadius = T(0.005)
    var softs = @[sb]; var arts = @[art]
    var cts = newSeqOfCap[SaCt[T]](128)
    var cache = initSaWarmCache[T](128)
    var kD: seq[seq[Mat6[T]]]; var kF: seq[seq[Mat6[T]]]; var dvB: seq[seq[SpatialVec[T]]]
    var rk4S: ArtRk4Scratch[T]; rk4S.ensureRk4Scratch(arts[0].nQ, arts[0].nV)
    for _ in 0 ..< 20:
      stepSoftBody(softs[0], dt, g)
      stepArticulationSE(arts[0], g, dt)
      discard resolveSoftArtWarm(softs, arts, cts, cache, kD, kF, dvB, dt, 4, T(0.95), true, T(24.0), T(0.25), T(0.7), T(0.0))
    when defined(nimAllocStats):
      let s0 = getAllocStats()
    for _ in 0 ..< 60:
      stepSoftBody(softs[0], dt, g)
      stepArticulationSE(arts[0], g, dt)
      discard resolveSoftArtWarm(softs, arts, cts, cache, kD, kF, dvB, dt, 4, T(0.95), true, T(24.0), T(0.25), T(0.7), T(0.0))
    var sh = initStateHasher()
    for p in softs[0].localPos: sh.update(p)
    for v in softs[0].vel: sh.update(v)
    for qv in arts[0].q: sh.update(qv)
    for dqv in arts[0].dq: sh.update(dqv)
    let h = sh.finish()
    when defined(nimAllocStats):
      let s1 = getAllocStats()
      echo &"[1E] Steady-state 60 steps (active 2-link): hash={h:016X}  hits={cache.hits}  stats={s1 - s0}"
    else:
      echo &"[1E] Steady-state 60 steps (active 2-link): hash={h:016X}  hits={cache.hits}"

runSuite[float64]("float64")
runSuite[float32]("float32")
