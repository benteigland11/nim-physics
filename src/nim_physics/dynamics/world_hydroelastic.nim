## Build Slice 76 (Notes 301-303): hydroelastic (pressure-field) compliant contact in PhysicsWorld.
## Included by world.nim. Pure geometry lives in collision/pressure_field.nim (Cartograph widget
## universal-pressure-field-contact3d-nim); types and pair rules in dynamics/hydroelastic.nim.
##
## Each quadrature point of a patch is one compliant normal row in the soft-constraint form of
## E. Catto, "Soft Constraints: Reinventing the Spring" (GDC 2011), with physical stiffness
## k_i = A_i g_i and Hunt-Crossley damping c_i = d p_i A_i: gamma = 1/(h (c + h k)), beta = h k/(c + h k),
## m_soft = 1/(J M^-1 J^T + gamma), bias = beta phi / h with phi = p/g. Rows are solved serially after the
## rigid contacts in every solve order; two Coulomb tangent rows per patch act at the centroid.

proc setHydroelastic*[T: SomeFloat](w: var PhysicsWorld[T]; b: BodyHandle; m: HydroMaterial[T]) =
  ## Makes body b hydroelastic (compliant unless m.rigid). Rigid point contact stays the default.
  doAssert w.arena.isAlive(b), "setHydroelastic: dead body handle"
  doAssert m.rigid or m.modulus > T(0), "setHydroelastic: modulus must be > 0"
  doAssert m.dissipation >= T(0) and m.friction >= T(0), "setHydroelastic: dissipation and friction must be >= 0"
  let idx = int(b.index)
  if w.hydro.slots.len <= idx: w.hydro.slots.setLen(idx + 1)
  if not w.hydro.slots[idx].active: inc w.hydro.count
  var mm = m
  if mm.resolution <= 0: mm.resolution = 16
  w.hydro.slots[idx] = HydroSlot[T](handle: b, active: true, material: mm)
  w.wakeBody(b)

proc clearHydroelastic*[T: SomeFloat](w: var PhysicsWorld[T]; b: BodyHandle) =
  let idx = int(b.index)
  if idx < w.hydro.slots.len and w.hydro.slots[idx].active and w.hydro.slots[idx].handle == b:
    w.hydro.slots[idx].active = false
    dec w.hydro.count

func hydroelastic*[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): Option[HydroMaterial[T]] =
  let idx = int(b.index)
  if idx < w.hydro.slots.len and w.hydro.slots[idx].active and w.hydro.slots[idx].handle == b and
      w.arena.isAlive(b):
    some(w.hydro.slots[idx].material)
  else:
    none(HydroMaterial[T])

proc restoreHydroSlots*[T: SomeFloat](w: var PhysicsWorld[T]; slots: openArray[HydroSlot[T]]) =
  ## Snapshot restore (HYDR): replaces every material; patches and rows are transient.
  w.hydro.slots.setLen(0)
  w.hydro.count = 0
  for s in slots:
    let idx = int(s.handle.index)
    if w.hydro.slots.len <= idx: w.hydro.slots.setLen(idx + 1)
    w.hydro.slots[idx] = s
    w.hydro.slots[idx].active = true
    inc w.hydro.count
  w.hydro.rows.setLen(0)
  w.hydro.patches.setLen(0)
  w.hydro.infos.setLen(0)

func hydroPatches*[T: SomeFloat](w: PhysicsWorld[T]): lent seq[PatchInfo[T]] {.inline.} =
  ## Pressure-field patches of the last step (pair order).
  w.hydro.infos

func hydroStats*[T: SomeFloat](w: PhysicsWorld[T]): HydroStats {.inline.} = w.hydro.stats

func hydroFallback*[T: SomeFloat](w: PhysicsWorld[T]): int {.inline.} =
  ## Number of pairs that fell back to rigid point contact in the last step.
  w.hydro.stats.fallbacks

func hydroSaturations*[T: SomeFloat](w: PhysicsWorld[T]): int {.inline.} =
  ## Number of saturated patches in the last step.
  w.hydro.stats.saturations

func hydroActive*[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} = w.hydro.count > 0

func hydroFaceOf[T: SomeFloat](w: PhysicsWorld[T]; rigid: int; target: Vec3[T];
                               corners: var array[4, Vec3[T]]): Plane[T] =
  ## Face of the rigid box nearest to target (largest |x_a| - h_a in box coordinates), as a plane with
  ## outward normal, plus its rectangle.
  let sim = w.arena.sims[rigid]
  let he = sim.shape.halfExtents
  let loc = rotate(conj(sim.rot), target - sim.pos)
  let la = [loc.x, loc.y, loc.z]
  let ha = [he.x, he.y, he.z]
  var best = 0
  var bestV = abs(la[0]) - ha[0]
  for a in 1 .. 2:
    let v = abs(la[a]) - ha[a]
    if v > bestV:
      best = a
      bestV = v
  let s = (if la[best] >= T(0): T(1) else: T(-1))
  var axes: array[3, Vec3[T]]
  axes[0] = rotate(sim.rot, vec3(T(1), T(0), T(0)))
  axes[1] = rotate(sim.rot, vec3(T(0), T(1), T(0)))
  axes[2] = rotate(sim.rot, vec3(T(0), T(0), T(1)))
  let n = axes[best] * s
  let fc = sim.pos + n * ha[best]
  let b1 = (best + 1) mod 3
  let b2 = (best + 2) mod 3
  let e1 = axes[b1] * ha[b1]
  let e2 = axes[b2] * ha[b2]
  corners[0] = fc + e1 + e2
  corners[1] = fc - e1 + e2
  corners[2] = fc - e1 - e2
  corners[3] = fc + e1 - e2
  plane(n, dot(n, fc))

proc hydroAddPatch[T: SomeFloat](w: var PhysicsWorld[T]; ia, ib: int32; q: PatchQuad[T]; dmp, mu, h: T;
                                 saturated: bool) =
  let n = patchNormal(q)
  let simA = unsafeAddr w.arena.sims[ia]
  let simB = unsafeAddr w.arena.sims[ib]
  let imA = w.arena.states[ia].invMass
  let imB = w.arena.states[ib].invMass
  let iIA = simA.invInertiaWorld
  let iIB = simB.invInertiaWorld
  let start = w.hydro.rows.len
  for i in 0 ..< q.count:
    let x = patchPoint(q, i)
    let rA = x - simA.pos
    let rB = x - simB.pos
    let rnA = cross(rA, n)
    let rnB = cross(rB, n)
    let kN = imA + imB + dot(rnA, iIA * rnA) + dot(rnB, iIB * rnB)
    let a = q.areas[i]
    let p = q.pressures[i]
    let g = q.gradients[i]
    let k = a * g
    let c = dmp * max(p, T(0)) * a
    let den = c + h * k
    if not (den > T(0)) or not (kN > T(0)): continue
    let gamma = T(1) / (h * den)
    w.hydro.rows.add(HydroRow[T](
      rA: rA, rB: rB, sep0: -p / g, mSoft: T(1) / (kN + gamma), gamma: gamma, beta: h * k / den,
      impulse: (if w.cfg.enableWarmStarting: h * a * max(p, T(0)) else: T(0))))
  let cnt = w.hydro.rows.len - start
  if cnt == 0: return
  let (t1, t2) = duffOnb(n)
  let c = patchCentroid(q)
  let rA = c - simA.pos
  let rB = c - simB.pos
  let rt1A = cross(rA, t1)
  let rt1B = cross(rB, t1)
  let rt2A = cross(rA, t2)
  let rt2B = cross(rB, t2)
  w.hydro.patches.add(HydroPatchRows[T](
    bodyA: ia, bodyB: ib, normal: n, t1: t1, t2: t2, rowStart: int32(start), rowCount: int32(cnt), mu: mu,
    rA: rA, rB: rB,
    k11: imA + imB + dot(rt1A, iIA * rt1A) + dot(rt1B, iIB * rt1B),
    k22: imA + imB + dot(rt2A, iIA * rt2A) + dot(rt2B, iIB * rt2B),
    k12: dot(rt1A, iIA * rt2A) + dot(rt1B, iIB * rt2B)))
  w.hydro.infos.add(PatchInfo[T](
    bodyA: simA.handle, bodyB: simB.handle, normal: n, centroid: c, area: q.area, maxPressure: q.maxPressure,
    depth: q.depth, pointCount: int32(cnt), saturated: saturated))

proc buildHydroPatches[T: SomeFloat](w: var PhysicsWorld[T]; dt: T; refresh = false) =
  ## Serial pass in canonical pair order (after narrowphase): pressure-field patches -> soft rows.
  w.hydro.rows.setLen(0)
  w.hydro.patches.setLen(0)
  w.hydro.infos.setLen(0)
  let previousStats = w.hydro.stats
  w.hydro.stats.patches = 0
  w.hydro.stats.rows = 0
  w.hydro.stats.fallbacks = 0
  w.hydro.stats.saturations = 0
  if w.hydro.count == 0: return
  let h = dt / T(max(1, w.cfg.substeps))
  # Relative velocity a step of gravity can add (one body supported, the other free): part of the margin.
  let gDv = length(w.cfg.gravity) * dt
  let wPtr = addr w
  for k in 0 ..< w.scratch.pairs.len:
    let ia = w.scratch.pairs[k].a
    let ib = w.scratch.pairs[k].b
    let dynA = w.arena.sims[ia].kind == btDynamic
    let dynB = w.arena.sims[ib].kind == btDynamic
    if not dynA and not dynB: continue
    if (not dynA or w.arena.isSleeping(ia)) and (not dynB or w.arena.isSleeping(ib)): continue
    if not layersCollide(w.arena.sims[ia].collisionLayer, w.arena.sims[ia].collisionMask,
                         w.arena.sims[ib].collisionLayer, w.arena.sims[ib].collisionMask): continue
    if isPairBlockedByJoint(wPtr, ia, ib): continue
    let mode = hydroPairMode(w.hydro, w.arena, ia, ib)
    case mode
    of hpNone: continue
    of hpFallback:
      inc w.hydro.stats.fallbacks
      inc w.hydro.stats.totalFallbacks
      continue
    else: discard
    let sa = w.hydro.hydroSlotOf(w.arena.sims[ia])
    let sb = w.hydro.hydroSlotOf(w.arena.sims[ib])
    let muA = (if sa >= 0: w.hydro.slots[sa].material.friction else: w.arena.sims[ia].friction)
    let muB = (if sb >= 0: w.hydro.slots[sb].material.friction else: w.arena.sims[ib].friction)
    let mu = sqrt(max(T(0), muA * muB))
    var q: PatchQuad[T]
    var rigidIdx, softIdx: int32
    var dmp: T
    if mode == hpSphereSphere:
      rigidIdx = ia
      softIdx = ib
      let ma = w.hydro.slots[sa].material
      let mb = w.hydro.slots[sb].material
      let ra = w.arena.sims[ia].shape.radius
      let rb = w.arena.sims[ib].shape.radius
      let dv = w.arena.sims[ib].pos - w.arena.sims[ia].pos
      let dl = length(dv)
      var mg = T(0)
      if dl > T(0):
        let vn = dot(w.arena.states[ib].linVel - w.arena.states[ia].linVel, dv) / dl
        mg = (max(T(0), -vn) + gDv) * dt
      q = sphereVsSpherePatch(ma.modulus, ra, w.arena.sims[ia].pos, mb.modulus, rb, w.arena.sims[ib].pos,
                              rings = max(ma.resolution, mb.resolution), margin = mg)
      let ka = ma.modulus / ra
      let kb = mb.modulus / rb
      dmp = (kb * ma.dissipation + ka * mb.dissipation) / (ka + kb)
    else:
      let aCompliant = sa >= 0 and not w.hydro.slots[sa].material.rigid
      softIdx = (if aCompliant: ia else: ib)
      rigidIdx = (if aCompliant: ib else: ia)
      let ms = w.hydro.slots[(if aCompliant: sa else: sb)].material
      dmp = ms.dissipation
      var corners: array[4, Vec3[T]]
      let simS = unsafeAddr w.arena.sims[softIdx]
      let pl = w.hydroFaceOf(rigidIdx, simS.pos, corners)
      # Speculative margin (Drake-style, Note 304): the approach of one step along the face normal (current
      # closing speed plus one step of gravity), plus the rotational sweep of a box.
      let vrel = w.arena.states[softIdx].linVel - w.arena.states[rigidIdx].linVel
      var sweep = max(T(0), -dot(vrel, pl.normal)) + gDv
      if mode == hpBoxBox:
        sweep += length(w.arena.states[softIdx].angVel - w.arena.states[rigidIdx].angVel) * length(simS.shape.halfExtents)
      let mg = sweep * dt
      if mode == hpSphereBox:
        q = sphereVsPlanePatch(ms.modulus, simS.shape.radius, simS.pos, pl, rings = ms.resolution, clip = corners,
                               margin = mg)
      else:
        q = boxVsPlanePatch(ms.modulus, simS.shape.halfExtents, transform(simS.rot, simS.pos), pl, clip = corners,
                            margin = mg)
    if q.count == 0: continue
    let saturated = q.depth > T(0.5) * w.hydro.hydroFieldDepth(w.arena, ia, ib)
    if saturated:
      inc w.hydro.stats.saturations
      inc w.hydro.stats.totalSaturations
    let before = w.hydro.patches.len
    w.hydroAddPatch(rigidIdx, softIdx, q, dmp, mu, h, saturated)
    if w.hydro.patches.len == before: continue
    if not refresh and dynA and dynB:
      if w.arena.isSleeping(ia) != w.arena.isSleeping(ib):
        w.arena.setAwake(ia)
        w.sleepTrackers[ia].resetSleepTracker()
        w.arena.setAwake(ib)
        w.sleepTrackers[ib].resetSleepTracker()
      w.scratch.islandEdges.add((ia, ib))
  w.hydro.stats.patches = w.hydro.patches.len
  w.hydro.stats.rows = w.hydro.rows.len

  if refresh:
    w.hydro.stats.fallbacks = previousStats.fallbacks
    w.hydro.stats.totalFallbacks = previousStats.totalFallbacks
    w.hydro.stats.saturations = max(previousStats.saturations, w.hydro.stats.saturations)
    w.hydro.stats.totalSaturations = previousStats.totalSaturations +
      int64(max(0, w.hydro.stats.saturations - previousStats.saturations))

proc refreshHydroPatches[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Relinearise pressure-field contacts at the current substep pose.
  let n = w.arena.len
  w.hydro.savedPoses.setLen(n)
  for i in 0 ..< n:
    if w.arena.sims[i].kind == btDynamic and not w.arena.isSleeping(i):
      w.hydro.savedPoses[i] = HydroSavedPose[T](pos: w.arena.sims[i].pos, rot: w.arena.sims[i].rot,
                                               invInertiaWorld: w.arena.sims[i].invInertiaWorld)
      w.arena.sims[i].pos = w.arena.sims[i].pos + w.arena.states[i].deltaPos
      let dr = w.arena.states[i].deltaRotVec
      if lengthSq(dr) > T(0):
        w.arena.sims[i].rot = normalize(quatFromRotationVector(dr) * w.arena.sims[i].rot)
        w.arena.sims[i].updateWorldInertia()

  swap(w.hydro.savedPatches, w.hydro.patches)

  w.buildHydroPatches(h * T(max(1, w.cfg.substeps)), true)

  for i in 0 ..< n:
    if w.arena.sims[i].kind == btDynamic and not w.arena.isSleeping(i):
      w.arena.sims[i].pos = w.hydro.savedPoses[i].pos
      w.arena.sims[i].rot = w.hydro.savedPoses[i].rot
      w.arena.sims[i].invInertiaWorld = w.hydro.savedPoses[i].invInertiaWorld

  var pj = 0
  for pi in 0 ..< w.hydro.patches.len:
    let ia = w.hydro.patches[pi].bodyA
    let ib = w.hydro.patches[pi].bodyB
    let normal = w.hydro.patches[pi].normal
    let r0 = int(w.hydro.patches[pi].rowStart)
    for ri in r0 ..< r0 + int(w.hydro.patches[pi].rowCount):
      let dA = w.arena.states[ia].deltaPos + cross(w.arena.states[ia].deltaRotVec, w.hydro.rows[ri].rA)
      let dB = w.arena.states[ib].deltaPos + cross(w.arena.states[ib].deltaRotVec, w.hydro.rows[ri].rB)
      w.hydro.rows[ri].sep0 -= dot(dB - dA, normal)
    # Patches are not necessarily stored with bodyA/bodyB in pair order (rigid body first).
    # Match in normalized pair order.
    let a0 = min(ia, ib)
    let b0 = max(ia, ib)
    while pj < w.hydro.savedPatches.len:
      let oa = min(w.hydro.savedPatches[pj].bodyA, w.hydro.savedPatches[pj].bodyB)
      let ob = max(w.hydro.savedPatches[pj].bodyA, w.hydro.savedPatches[pj].bodyB)
      if oa < a0 or (oa == a0 and ob < b0): inc pj
      else: break
    if pj < w.hydro.savedPatches.len and w.hydro.savedPatches[pj].bodyA == ia and
        w.hydro.savedPatches[pj].bodyB == ib:
      let old = w.hydro.savedPatches[pj]
      let ft = old.t1 * old.tImpulse1 + old.t2 * old.tImpulse2
      w.hydro.patches[pi].tImpulse1 = dot(ft, w.hydro.patches[pi].t1)
      w.hydro.patches[pi].tImpulse2 = dot(ft, w.hydro.patches[pi].t2)
      inc pj

template hydroApply[T](w: var PhysicsWorld[T]; ia, ib: int32; rA, rB, p: Vec3[T]) =
  if w.arena.sims[ia].kind == btDynamic:
    w.arena.states[ia].linVel = w.arena.states[ia].linVel - p * w.arena.states[ia].invMass
    w.arena.states[ia].angVel = w.arena.states[ia].angVel - (w.arena.sims[ia].invInertiaWorld * cross(rA, p))
  if w.arena.sims[ib].kind == btDynamic:
    w.arena.states[ib].linVel = w.arena.states[ib].linVel + p * w.arena.states[ib].invMass
    w.arena.states[ib].angVel = w.arena.states[ib].angVel + (w.arena.sims[ib].invInertiaWorld * cross(rB, p))

proc hydroWarmStart[T: SomeFloat](w: var PhysicsWorld[T]) =
  if w.hydro.patches.len == 0: return
  let warm = w.cfg.enableWarmStarting
  for pi in 0 ..< w.hydro.patches.len:
    let ia = w.hydro.patches[pi].bodyA
    let ib = w.hydro.patches[pi].bodyB
    let n = w.hydro.patches[pi].normal
    let r0 = int(w.hydro.patches[pi].rowStart)
    for ri in r0 ..< r0 + int(w.hydro.patches[pi].rowCount):
      if not warm: w.hydro.rows[ri].impulse = T(0)
      let lam = w.hydro.rows[ri].impulse
      if lam != T(0):
        w.hydroApply(ia, ib, w.hydro.rows[ri].rA, w.hydro.rows[ri].rB, n * lam)
    if not warm:
      w.hydro.patches[pi].tImpulse1 = T(0)
      w.hydro.patches[pi].tImpulse2 = T(0)
    if w.hydro.patches[pi].tImpulse1 != T(0) or w.hydro.patches[pi].tImpulse2 != T(0):
      let pt = w.hydro.patches[pi].t1 * w.hydro.patches[pi].tImpulse1 + w.hydro.patches[pi].t2 * w.hydro.patches[pi].tImpulse2
      w.hydroApply(ia, ib, w.hydro.patches[pi].rA, w.hydro.patches[pi].rB, pt)

proc hydroFriction[T: SomeFloat](w: var PhysicsWorld[T]; pi: int) {.inline.} =
  let ia = w.hydro.patches[pi].bodyA
  let ib = w.hydro.patches[pi].bodyB
  let rA = w.hydro.patches[pi].rA
  let rB = w.hydro.patches[pi].rB
  let vA = w.arena.states[ia].linVel + cross(w.arena.states[ia].angVel, rA)
  let vB = w.arena.states[ib].linVel + cross(w.arena.states[ib].angVel, rB)
  let vRel = vB - vA
  let t1 = w.hydro.patches[pi].t1
  let t2 = w.hydro.patches[pi].t2
  let vt1 = dot(vRel, t1)
  let vt2 = dot(vRel, t2)
  let k11 = w.hydro.patches[pi].k11
  let k12 = w.hydro.patches[pi].k12
  let k22 = w.hydro.patches[pi].k22
  let det = k11 * k22 - k12 * k12
  var dJ1, dJ2: T
  if det > eps[T]() * eps[T]():
    let invDet = T(1) / det
    dJ1 = -(k22 * vt1 - k12 * vt2) * invDet
    dJ2 = -(-k12 * vt1 + k11 * vt2) * invDet
  let old1 = w.hydro.patches[pi].tImpulse1
  let old2 = w.hydro.patches[pi].tImpulse2
  var n1 = old1 + dJ1
  var n2 = old2 + dJ2
  let maxF = w.hydro.patches[pi].mu * w.hydro.patches[pi].normalSum
  let magSq = n1 * n1 + n2 * n2
  if magSq > maxF * maxF:
    let mag = sqrt(magSq)
    if mag > T(0):
      n1 *= maxF / mag
      n2 *= maxF / mag
    else:
      n1 = T(0)
      n2 = T(0)
  w.hydro.patches[pi].tImpulse1 = n1
  w.hydro.patches[pi].tImpulse2 = n2
  w.hydroApply(ia, ib, rA, rB, t1 * (n1 - old1) + t2 * (n2 - old2))

const HydroActiveSetPasses = 6

proc hydroGauss[T: SomeFloat](a: var array[12, array[12, T]]; b: var array[12, T]; n: int): bool =
  ## Gaussian elimination with partial pivoting on the leading n x n block (n <= 12).
  for c in 0 ..< n:
    var piv = c
    var best = abs(a[c][c])
    for r in c + 1 ..< n:
      if abs(a[r][c]) > best:
        best = abs(a[r][c])
        piv = r
    if not (best > T(0)): return false
    if piv != c:
      swap(a[piv], a[c])
      swap(b[piv], b[c])
    let inv = T(1) / a[c][c]
    for r in c + 1 ..< n:
      let f = a[r][c] * inv
      if f != T(0):
        for k in c ..< n: a[r][k] -= f * a[c][k]
        b[r] -= f * b[c]
  for c in countdown(n - 1, 0):
    var s = b[c]
    for k in c + 1 ..< n: s -= a[c][k] * b[k]
    b[c] = s / a[c][c]
  true

proc hydroSolvePatch[T: SomeFloat](w: var PhysicsWorld[T]; pi: int; invH: T) =
  ## Exact solve of one patch's soft normal rows (the Gauss-Seidel fixed point of the same Catto rows):
  ## (I + M^-1 J^T G^-1 J) v = w0 - M^-1 J^T G^-1 b in body velocity space (6 or 12 unknowns), with an
  ## active set for lambda >= 0. Then lambda_i = -(J_i v + b_i) / gamma_i and the impulse changes are
  ## applied row by row.
  let ia = w.hydro.patches[pi].bodyA
  let ib = w.hydro.patches[pi].bodyB
  let n = w.hydro.patches[pi].normal
  let r0 = int(w.hydro.patches[pi].rowStart)
  let r1 = r0 + int(w.hydro.patches[pi].rowCount)
  let dynA = w.arena.sims[ia].kind == btDynamic
  let dynB = w.arena.sims[ib].kind == btDynamic
  let oA = (if dynA: 0 else: -1)
  let oB = (if dynB: (if dynA: 6 else: 0) else: -1)
  let nd = (if dynA: 6 else: 0) + (if dynB: 6 else: 0)
  if nd == 0: return
  template jrow(ri: int; j: var array[12, T]) =
    if oA >= 0:
      let c = cross(w.hydro.rows[ri].rA, n)
      j[oA] = -n.x; j[oA+1] = -n.y; j[oA+2] = -n.z
      j[oA+3] = -c.x; j[oA+4] = -c.y; j[oA+5] = -c.z
    if oB >= 0:
      let c = cross(w.hydro.rows[ri].rB, n)
      j[oB] = n.x; j[oB+1] = n.y; j[oB+2] = n.z
      j[oB+3] = c.x; j[oB+4] = c.y; j[oB+5] = c.z
  # Current velocities and the patch's old normal impulse in body space.
  var vc, pOld: array[12, T]
  if oA >= 0:
    let st = w.arena.states[ia]
    vc[oA] = st.linVel.x; vc[oA+1] = st.linVel.y; vc[oA+2] = st.linVel.z
    vc[oA+3] = st.angVel.x; vc[oA+4] = st.angVel.y; vc[oA+5] = st.angVel.z
  if oB >= 0:
    let st = w.arena.states[ib]
    vc[oB] = st.linVel.x; vc[oB+1] = st.linVel.y; vc[oB+2] = st.linVel.z
    vc[oB+3] = st.angVel.x; vc[oB+4] = st.angVel.y; vc[oB+5] = st.angVel.z
  var bias: array[PatchCapacity, T]
  var active: array[PatchCapacity, bool]
  for ri in r0 ..< r1:
    var j: array[12, T]
    jrow(ri, j)
    let lam = w.hydro.rows[ri].impulse
    if lam != T(0):
      for k in 0 ..< nd: pOld[k] += j[k] * lam
    let rA = w.hydro.rows[ri].rA
    let rB = w.hydro.rows[ri].rB
    let dA = w.arena.states[ia].deltaPos + cross(w.arena.states[ia].deltaRotVec, rA)
    let dB = w.arena.states[ib].deltaPos + cross(w.arena.states[ib].deltaRotVec, rB)
    let sep = w.hydro.rows[ri].sep0 + dot(dB - dA, n)
    bias[ri - r0] = w.hydro.rows[ri].beta * sep * invH
    active[ri - r0] = true
  # M^-1 applied to a body-space vector.
  template applyMinv(src: array[12, T]; dst: var array[12, T]) =
    if oA >= 0:
      let im = w.arena.states[ia].invMass
      let a = w.arena.sims[ia].invInertiaWorld * vec3(src[oA+3], src[oA+4], src[oA+5])
      dst[oA] = im * src[oA]; dst[oA+1] = im * src[oA+1]; dst[oA+2] = im * src[oA+2]
      dst[oA+3] = a.x; dst[oA+4] = a.y; dst[oA+5] = a.z
    if oB >= 0:
      let im = w.arena.states[ib].invMass
      let a = w.arena.sims[ib].invInertiaWorld * vec3(src[oB+3], src[oB+4], src[oB+5])
      dst[oB] = im * src[oB]; dst[oB+1] = im * src[oB+1]; dst[oB+2] = im * src[oB+2]
      dst[oB+3] = a.x; dst[oB+4] = a.y; dst[oB+5] = a.z
  var w0: array[12, T]
  block:
    var mp: array[12, T]
    applyMinv(pOld, mp)
    for k in 0 ..< nd: w0[k] = vc[k] - mp[k]
  var vf: array[12, T]
  var solved = false
  for pass in 0 ..< HydroActiveSetPasses:
    var S: array[12, array[12, T]]
    var q: array[12, T]
    var anyActive = false
    for ri in r0 ..< r1:
      if not active[ri - r0]: continue
      anyActive = true
      var j: array[12, T]
      jrow(ri, j)
      let g = T(1) / w.hydro.rows[ri].gamma
      let gb = g * bias[ri - r0]
      for r in 0 ..< nd:
        if j[r] == T(0): continue
        let gj = g * j[r]
        q[r] += gb * j[r]
        for c in 0 ..< nd: S[r][c] += gj * j[c]
    if not anyActive:
      vf = w0
      solved = true
      break
    var A: array[12, array[12, T]]
    for c in 0 ..< nd:
      var col, mcol: array[12, T]
      for r in 0 ..< nd: col[r] = S[r][c]
      applyMinv(col, mcol)
      for r in 0 ..< nd: A[r][c] = mcol[r] + (if r == c: T(1) else: T(0))
    var mq: array[12, T]
    applyMinv(q, mq)
    var rhs: array[12, T]
    for k in 0 ..< nd: rhs[k] = w0[k] - mq[k]
    if not hydroGauss(A, rhs, nd): break
    vf = rhs
    solved = true
    var changed = false
    for ri in r0 ..< r1:
      var j: array[12, T]
      jrow(ri, j)
      var jv = T(0)
      for k in 0 ..< nd: jv += j[k] * vf[k]
      let lam = -(jv + bias[ri - r0]) / w.hydro.rows[ri].gamma
      let want = lam > T(0)
      if want != active[ri - r0]:
        active[ri - r0] = want
        changed = true
    if not changed: break
  var sum = T(0)
  for ri in r0 ..< r1:
    var nw = T(0)
    if solved and active[ri - r0]:
      var j: array[12, T]
      jrow(ri, j)
      var jv = T(0)
      for k in 0 ..< nd: jv += j[k] * vf[k]
      nw = max(T(0), -(jv + bias[ri - r0]) / w.hydro.rows[ri].gamma)
    elif not solved:
      nw = w.hydro.rows[ri].impulse
    let old = w.hydro.rows[ri].impulse
    w.hydro.rows[ri].impulse = nw
    sum += nw
    if nw != old:
      w.hydroApply(ia, ib, w.hydro.rows[ri].rA, w.hydro.rows[ri].rB, n * (nw - old))
  w.hydro.patches[pi].normalSum = sum

proc hydroSolve[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Forward and reverse sweeps over the patches: exact patch-block solve of the compliant normal rows,
  ## then friction. Symmetric sweeps avoid ordering bias, especially at high mass ratios.
  if w.hydro.patches.len == 0: return
  let invH = T(1) / h
  for pi in 0 ..< w.hydro.patches.len:
    w.hydroSolvePatch(pi, invH)
    w.hydroFriction(pi)
  if w.hydro.patches.len > 1:
    for pi in countdown(w.hydro.patches.len - 1, 0):
      w.hydroSolvePatch(pi, invH)
      w.hydroFriction(pi)

proc hydroRelax[T: SomeFloat](w: var PhysicsWorld[T]) =
  ## Relaxation pass: friction only (the compliant normal rows are already implicit springs).
  for pi in 0 ..< w.hydro.patches.len:
    w.hydroFriction(pi)

proc hydroFinish[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  if w.hydro.patches.len == 0: return
  let invH = T(1) / h
  for pi in 0 ..< w.hydro.patches.len:
    var sum = T(0)
    let r0 = int(w.hydro.patches[pi].rowStart)
    for ri in r0 ..< r0 + int(w.hydro.patches[pi].rowCount):
      sum += w.hydro.rows[ri].impulse
    let fN = sum * invH
    w.hydro.infos[pi].normalForce = fN
    w.hydro.infos[pi].force = w.hydro.patches[pi].normal * fN +
      (w.hydro.patches[pi].t1 * w.hydro.patches[pi].tImpulse1 + w.hydro.patches[pi].t2 * w.hydro.patches[pi].tImpulse2) * invH
