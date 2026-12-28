## Slice 65 Slot 0 probe (Cycle 256): MPM + GRAN rollback state classification (snapshot wave 4).
## Ephemeral: nim c -r -d:release --hints:off --path:src --path:. vault/prototypes/slice65_wave4_probe.nim
import std/[importutils, strformat]
import nim_physics
import nim_physics/soft/mls_mpm
import nim_physics/granular/dem

# ---------------- MPM ----------------
proc buildMpm[T: SomeFloat](kind: int): MpmCore[T] =
  var cfg = defaultMpmConfig[T](nx = 20'i32, ny = 20'i32, nz = 20'i32, h = T(0.05))
  result = initMpmCore(cfg)
  let m = case kind
    of 0: mpmElastic[T](T(2e4), T(0.3))
    of 1: mpmSnow[T](T(1.4e5), T(0.2))
    of 2: mpmSand[T](T(3.5e5), T(0.3), T(30))
    else: mpmVonMises[T](T(2e5), T(0.3), T(800))
  let mi = result.addMaterial(m)
  discard result.addParticleBox(mpmVec3(T(0.3), T(0.4), T(0.3)), mpmVec3(T(0.6), T(0.7), T(0.6)),
    mpmVec3(T(0.5), T(-1), T(0.2)), T(1000), T(0.025), mi)

func sameParticles[T](a, b: MpmCore[T]): bool =
  if a.particles.len != b.particles.len: return false
  for i in 0 ..< a.particles.len:
    let p = a.particles[i]; let q = b.particles[i]
    if p.pos != q.pos or p.vel != q.vel or p.C != q.C or p.F != q.F or p.Jp != q.Jp: return false
  true

proc mpmCase[T: SomeFloat](kind: int) =
  const dt = 1.0 / 120.0
  var core = buildMpm[T](kind)
  for _ in 0 ..< 30: core.stepMpmCore(T(dt))
  let saved = core                         # deep value copy = the "snapshot"
  for _ in 0 ..< 20: core.stepMpmCore(T(dt))
  let reference = core
  # (A) in-place restore of particles/tau/stepStamp, stale nodeStamp kept
  var a = core
  a.particles = saved.particles; a.particleTau = saved.particleTau
  a.tauDirty = saved.tauDirty; a.stepStamp = saved.stepStamp
  for _ in 0 ..< 20: a.stepMpmCore(T(dt))
  # (B) same, nodeStamp zeroed (+ stepStamp kept)
  var b = core
  b.particles = saved.particles; b.particleTau = saved.particleTau
  b.tauDirty = saved.tauDirty; b.stepStamp = saved.stepStamp
  for i in 0 ..< b.nodeStamp.len: b.nodeStamp[i] = 0
  for _ in 0 ..< 20: b.stepMpmCore(T(dt))
  # (C) fresh core, particles restored, tau NOT serialized -> tauDirty = true
  var c = buildMpm[T](kind)
  c.particles = saved.particles; c.stepStamp = saved.stepStamp; c.tauDirty = true
  for _ in 0 ..< 20: c.stepMpmCore(T(dt))
  # (D) fresh core, particles + tau restored
  var d = buildMpm[T](kind)
  d.particles = saved.particles; d.particleTau = saved.particleTau
  d.tauDirty = saved.tauDirty; d.stepStamp = saved.stepStamp
  for _ in 0 ..< 20: d.stepMpmCore(T(dt))
  # divergent replay: perturb velocities after restore (rollback netcode with corrected input)
  proc perturb(cc: var MpmCore[T]) =
    for i in 0 ..< cc.particles.len:
      cc.particles[i].vel.x += T(0.8); cc.particles[i].vel.y += T(-1.5)
  var e = core
  e.particles = saved.particles; e.particleTau = saved.particleTau
  e.tauDirty = saved.tauDirty; e.stepStamp = saved.stepStamp
  perturb(e)
  var f = core
  f.particles = saved.particles; f.particleTau = saved.particleTau
  f.tauDirty = saved.tauDirty; f.stepStamp = saved.stepStamp
  for i in 0 ..< f.nodeStamp.len: f.nodeStamp[i] = 0
  perturb(f)
  var g = buildMpm[T](kind)
  g.particles = saved.particles; g.particleTau = saved.particleTau
  g.tauDirty = saved.tauDirty; g.stepStamp = saved.stepStamp
  perturb(g)
  var exact1 = 0
  for s in core.nodeStamp:
    if s == saved.stepStamp + 1: inc exact1
  for _ in 0 ..< 20:
    e.stepMpmCore(T(dt)); f.stepMpmCore(T(dt)); g.stepMpmCore(T(dt))
  echo &"   divergent: nodesWithStamp=S+1:{exact1} E(staleStamp)=={sameParticles(e, g)} F(zeroStamp)=={sameParticles(f, g)} (vs fresh core)"
  # tau recompute check at the snapshot point
  var tauDiff = 0
  var reprojF = 0
  for i in 0 ..< saved.particles.len:
    var p = saved.particles[i]
    let t2 = projectAndComputeTau(p, saved.materials[int(p.matIdx)])
    if t2 != saved.particleTau[i]: inc tauDiff
    if p.F != saved.particles[i].F or p.Jp != saved.particles[i].Jp: inc reprojF
  # stamp aliasing exposure
  var aliased = 0
  for s in core.nodeStamp:
    if s > saved.stepStamp: inc aliased
  echo &"MPM {$T} kind={kind} n={saved.particles.len} tauDirtyAtSave={saved.tauDirty} stepStamp {saved.stepStamp}->{core.stepStamp} futureStampedNodes={aliased} | A(staleStamp)={sameParticles(a, reference)} B(zeroStamp)={sameParticles(b, reference)} C(fresh,tauRecompute)={sameParticles(c, reference)} D(fresh,tau)={sameParticles(d, reference)} tauRecomputeMismatch={tauDiff} reprojectionChangedF={reprojF}"

# ---------------- GRAN ----------------
privateAccess(GranularSystem)

proc buildGran[T: SomeFloat](): GranularSystem[T] =
  var cfg = initGranularConfig[T]()
  cfg.stiffnessScale = T(1e-3)
  result = initGranularSystem[T](cfg)
  let m = result.addGranularMaterial(initGranularMaterial[T](T(7e10), T(0.22), T(2500), T(0.8), T(0.4), T(0.05)))
  discard result.addGranularPlane(vec3(T(0), T(0), T(0)), vec3(T(0), T(1), T(0)))
  var k = 0
  for ix in 0 ..< 6:
    for iy in 0 ..< 8:
      for iz in 0 ..< 6:
        let r = T(0.01) * (T(1) + T(0.3) * T((k * 7) mod 5) / T(5))
        discard result.addGrain(vec3(T(ix) * T(0.03), T(0.02) + T(iy) * T(0.03), T(iz) * T(0.03)), r, m,
          vel = vec3(T((k mod 3) - 1) * T(0.1), T(0), T(0)))
        inc k

func sameGran[T](a, b: GranularSystem[T]): bool =
  a.pos == b.pos and a.vel == b.vel and a.omega == b.omega and a.hKey == b.hKey and
    a.hSpring == b.hSpring and a.hRoll == b.hRoll

proc granCase[T: SomeFloat]() =
  const dt = 1.0 / 240.0
  var g = buildGran[T]()
  for _ in 0 ..< 40: g.stepGranular(T(dt))
  let saved = g
  for _ in 0 ..< 30: g.stepGranular(T(dt))
  let reference = g
  # helper: rebuild the Verlet list from a given position set
  template rebuildAt(s: var GranularSystem[T]; at: seq[Vec3[T]]) =
    let cur = s.pos
    s.pos = at
    s.rebuildNeighbors()
    s.pos = cur
  # (A) fresh system, STATE only (pos/vel/omega/history), list rebuilt from CURRENT pos
  var a = buildGran[T]()
  a.pos = saved.pos; a.vel = saved.vel; a.omega = saved.omega
  a.hKey = saved.hKey; a.hSpring = saved.hSpring; a.hRoll = saved.hRoll
  a.rebuildNeighbors()
  for _ in 0 ..< 30: a.stepGranular(T(dt))
  # (B) fresh system, STATE + refPos, list rebuilt FROM refPos
  var b = buildGran[T]()
  b.pos = saved.pos; b.vel = saved.vel; b.omega = saved.omega
  b.hKey = saved.hKey; b.hSpring = saved.hSpring; b.hRoll = saved.hRoll
  b.rebuildAt(saved.refPos)
  let listSame = b.pairs.len == saved.pairs.len and b.pairStart == saved.pairStart
  var pairsEq = listSame
  if listSame:
    for i in 0 ..< b.pairs.len:
      if b.pairs[i].a != saved.pairs[i].a or b.pairs[i].b != saved.pairs[i].b: pairsEq = false
  for _ in 0 ..< 30: b.stepGranular(T(dt))
  # (C) in-place rollback into the advanced system with (B) recipe
  var c = reference
  c.pos = saved.pos; c.vel = saved.vel; c.omega = saved.omega
  c.hKey = saved.hKey; c.hSpring = saved.hSpring; c.hRoll = saved.hRoll
  c.rebuildAt(saved.refPos); c.dtDirty = true
  for _ in 0 ..< 30: c.stepGranular(T(dt))
  # rebuild count during the replay window
  echo &"GRAN {$T} n={saved.pos.len} contacts(hist)={saved.hKey.len} rebuilds(save->ref)={saved.stats.neighborRebuilds}->{reference.stats.neighborRebuilds} dtDem={saved.dtDem} | A(listFromPos)={sameGran(a, reference)} B(listFromRefPos)={sameGran(b, reference)} listBitEqual={pairsEq} C(inPlace)={sameGran(c, reference)}"

for k in 0 .. 3:
  mpmCase[float64](k)
  mpmCase[float32](k)
granCase[float64]()
granCase[float32]()
