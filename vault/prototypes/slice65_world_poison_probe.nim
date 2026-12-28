## Slice 65 Slot 1 probe (Cycle 257): world-level poison probe + encode cost for MPMS/GRAN (snapshot wave 4).
## Ephemeral: nim c -r -d:release --hints:off --path:src --path:. vault/prototypes/slice65_world_poison_probe.nim
import std/[importutils, strformat, monotimes, times, math]
import nim_physics
import nim_physics/soft/mls_mpm
import nim_physics/granular/dem
import cg/universal_binary_codec_nim/src/binary_codec_lib as cgCodec

privateAccess(GranularSystem)

proc build[T: SomeFloat](kind: int; withMpm, withGran: bool; nGrainSide: int): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0)); cfg.substeps = 2
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(0.6), T(0.05), T(0.6)), vec3(T(0.6), T(-0.05), T(0.6)))
  discard result.createBoxBody(vec3(T(0.06), T(0.06), T(0.06)), vec3(T(0.5), T(0.07), T(0.5)), mass = T(0.4))
  discard result.createBoxBody(vec3(T(0.03), T(0.03), T(0.03)), vec3(T(0.9), T(0.04), T(0.9)), mass = T(0.05))
  if withMpm:
    var mpm = initMlsMpmSystem[T](nx = 24'i32, ny = 16'i32, nz = 24'i32, h = T(0.05),
      origin = vec3(T(0), T(0), T(0)), gravity = vec3(T(0), T(-9.81), T(0)), maxSubsteps = 8'i32)
    let m = case kind
      of 0: mpmElastic[T](T(2e4), T(0.3))
      of 1: mpmSnow[T](T(1.4e5), T(0.2))
      of 2: mpmSand[T](T(5e4), T(0.3), T(28))
      else: mpmVonMises[T](T(2e5), T(0.3), T(800))
    let mi = mpm.addMpmMaterial(m)
    discard mpm.addMpmCylinder(baseCenter = vec3(T(0.38), T(0.12), T(0.5)), radius = T(0.08), height = T(0.2),
      vel = vec3(T(0.6), T(0), T(0)), density = T(1600), spacing = T(0.025), matIdx = mi)
    discard result.addMlsMpmSystem(mpm)
  if withGran:
    var gc = initGranularConfig[T](); gc.stiffnessScale = T(1e-4)
    var g = initGranularSystem[T](gc)
    let glass = g.addGranularMaterial(initGranularMaterial(T(7e10), T(0.22), T(2500), T(0.6), T(0.4), T(0.05)))
    var k = 0
    for i in 0 ..< nGrainSide:
      for j in 0 ..< nGrainSide:
        for l in 0 ..< 4:
          discard g.addGrain(vec3(T(0.8) + T(0.025) * T(i), T(0.05) + T(0.025) * T(l), T(0.8) + T(0.025) * T(j)),
            T(0.01) - T(0.001) * T((i + j + l) mod 3), glass, vel = vec3(T(0.2) * T((k mod 3) - 1), T(0), T(0)))
          inc k
    discard g.addGranularPlane(vec3(T(0), T(0), T(0)), vec3(T(0), T(1), T(0)))
    discard result.addGranularSystem(g)

proc poison[T: SomeFloat](w: var PhysicsWorld[T]) =
  let bad = T(NaN)
  for s in w.mpmSystems.mitems:
    for v in s.snapPos.mitems: v = vec3(bad, bad, bad)
    for v in s.snapWoke.mitems: v = 1'u8
    for v in s.core.gridM.mitems: v = bad
    for v in s.core.gridP.mitems: v = MpmVec3[T](x: bad, y: bad, z: bad)
    for v in s.core.gridV.mitems: v = MpmVec3[T](x: bad, y: bad, z: bad)
    for v in s.core.nodeStamp.mitems: v = 0'u32         # decode recipe: zero-filled
    s.core.activeNodes.setLen(0)
  for g in w.granularSystems.mitems:
    for v in g.force.mitems: v = vec3(bad, bad, bad)
    for v in g.torque.mitems: v = vec3(bad, bad, bad)
    for v in g.snapPos.mitems: v = vec3(bad, bad, bad)
    for v in g.bodyImpLin.mitems: v = vec3(bad, bad, bad)
    for v in g.bodyImpAng.mitems: v = vec3(bad, bad, bad)
    for v in g.bodyTouched.mitems: v = 1'u8
    g.nKey.setLen(3); g.nKey[0] = 77; g.nSpring.setLen(3); g.nRoll.setLen(3)
    g.dtDem = bad; g.dtDirty = true
    # decode recipe: rebuild Verlet list from serialized refPos
    let cur = g.pos
    g.pos = g.refPos
    let st = g.stats
    g.rebuildNeighbors()
    g.stats = st
    g.pos = cur

proc encodeCost[T: SomeFloat](w: PhysicsWorld[T]; bw: var BinWriter): int =
  ## Proxy for the MPMS/GRAN payload: every field Note 257 classifies as serialized.
  bw.reset()
  for s in w.mpmSystems:
    for p in s.core.particles:
      for v in [p.pos.x, p.pos.y, p.pos.z, p.vel.x, p.vel.y, p.vel.z]: bw.putFloat(v)
      for c in [p.C.c0, p.C.c1, p.C.c2, p.F.c0, p.F.c1, p.F.c2]:
        bw.putFloat(c.x); bw.putFloat(c.y); bw.putFloat(c.z)
      bw.putFloat(p.mass); bw.putFloat(p.vol0); bw.putFloat(p.Jp); bw.putI32(p.matIdx)
    for t in s.core.particleTau:
      for c in [t.c0, t.c1, t.c2]:
        bw.putFloat(c.x); bw.putFloat(c.y); bw.putFloat(c.z)
    bw.putU32(s.core.stepStamp)
  for g in w.granularSystems:
    for i in 0 ..< g.pos.len:
      for v in [g.pos[i], g.vel[i], g.omega[i], g.refPos[i]]:
        bw.putFloat(v.x); bw.putFloat(v.y); bw.putFloat(v.z)
      bw.putFloat(g.radius[i]); bw.putFloat(g.mass[i]); bw.putFloat(g.inertia[i]); bw.putI32(g.matIdx[i])
    for i in 0 ..< g.hKey.len:
      bw.putU64(cast[uint64](g.hKey[i]))
      for v in [g.hSpring[i], g.hRoll[i]]:
        bw.putFloat(v.x); bw.putFloat(v.y); bw.putFloat(v.z)
  bw.len

proc poisonCase[T: SomeFloat](kind: int) =
  const dt = 1.0 / 120.0
  var w = build[T](kind, true, true, 6)
  for _ in 0 ..< 25: w.step(T(dt))
  var w2 = w
  poison(w2)
  var firstDiff = -1
  for s in 0 ..< 40:
    w.step(T(dt)); w2.step(T(dt))
    if firstDiff < 0 and worldStateHash(w) != worldStateHash(w2): firstDiff = s
  var mpmEq = w.mpmSystems[0].core.particles.len == w2.mpmSystems[0].core.particles.len
  for i in 0 ..< w.mpmSystems[0].core.particles.len:
    let p = w.mpmSystems[0].core.particles[i]; let q = w2.mpmSystems[0].core.particles[i]
    if p.pos != q.pos or p.F != q.F or p.vel != q.vel: mpmEq = false
  let g = w.granularSystems[0]; let g2 = w2.granularSystems[0]
  let granEq = g.pos == g2.pos and g.vel == g2.vel and g.omega == g2.omega and g.hKey == g2.hKey and g.hSpring == g2.hSpring
  let statsEq = g.stats == g2.stats
  # wall-history keys referencing rigid bodies (negative half: -1 - (planes + denseIdx))
  var bodyKeys = 0
  for key in g.hKey:
    let lo = int32(key - ((key shr 32) shl 32) - 0x8000_0000'i64)
    let wk = -1'i32 - lo
    if lo < 0 and wk >= int32(g.planes.len): inc bodyKeys
  echo &"POISON {$T} kind={kind} mpmN={w.mpmSystems[0].core.particles.len} grains={g.pos.len} hist={g.hKey.len} bodyWallKeys={bodyKeys} firstHashDiffStep={firstDiff} mpmBitEq={mpmEq} granBitEq={granEq} statsEq={statsEq}"

proc costCase[T: SomeFloat](withMpm, withGran: bool; side: int) =
  const dt = 1.0 / 120.0
  var w = build[T](2, withMpm, withGran, side)
  for _ in 0 ..< 10: w.step(T(dt))
  var steps: seq[float]
  for _ in 0 ..< 10:
    let t0 = getMonoTime(); w.step(T(dt)); steps.add(float((getMonoTime() - t0).inNanoseconds) / 1e3)
  var bw = initBinWriter(1 shl 20)
  var enc: seq[float]
  var bytes = 0
  for _ in 0 ..< 20:
    let t0 = getMonoTime(); bytes = encodeCost(w, bw); enc.add(float((getMonoTime() - t0).inNanoseconds) / 1e3)
  var cp: seq[float]
  for _ in 0 ..< 5:
    let t0 = getMonoTime(); var w3 = w; poison(w3); cp.add(float((getMonoTime() - t0).inNanoseconds) / 1e3)
    doAssert w3.mpmSystems.len == w.mpmSystems.len
  proc med(x: seq[float]): float =
    var y = x; y.sort(); y[y.len div 2]
  let nP = (if withMpm: w.mpmSystems[0].core.particles.len else: 0)
  let nG = (if withGran: w.granularSystems[0].pos.len else: 0)
  echo &"COST {$T} mpmN={nP} grains={nG} stepMedian={med(steps):.0f}us payload={bytes}B encodeMedian={med(enc):.1f}us ({100.0*med(enc)/med(steps):.2f}% of step) restoreProxy(copy+rebuild)={med(cp):.0f}us ({100.0*med(cp)/med(steps):.2f}%)"

import std/algorithm
for k in 0 .. 3:
  poisonCase[float64](k)
  poisonCase[float32](k)
costCase[float64](true, false, 6)
costCase[float64](false, true, 16)
costCase[float32](false, true, 16)
costCase[float64](true, true, 10)
