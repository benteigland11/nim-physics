import std/[unittest, math]
import mls_mpm3d_lib

proc checkSvdCase[T: SomeFloat](F: MpmMat3[T]; tol: T) =
  let (U, S, V) = signedSvd3(F)
  let recon = U * mpmMat3Diag(S) * transpose(V)
  let diff = F - recon
  let err = max(max(length(diff.c0), length(diff.c1)), length(diff.c2))
  let scale = max(T(1), max(max(length(F.c0), length(F.c1)), length(F.c2)))
  check err <= tol * scale
  let uOrt = transpose(U) * U - identityMpmMat3[T]()
  let vOrt = transpose(V) * V - identityMpmMat3[T]()
  check max(max(length(uOrt.c0), length(uOrt.c1)), length(uOrt.c2)) <= tol
  check max(max(length(vOrt.c0), length(vOrt.c1)), length(vOrt.c2)) <= tol
  check abs(determinant(U) - T(1)) <= tol
  check abs(determinant(V) - T(1)) <= tol
  check S.x >= S.y - tol * scale
  check S.y >= abs(S.z) - tol * scale

suite "universal-mls-mpm3d-nim":
  test "signedSvd3 exactness on f64 and f32":
    checkSvdCase(identityMpmMat3[float64](), 1e-12)
    checkSvdCase(zeroMpmMat3[float64](), 1e-12)
    checkSvdCase(mpmMat3Diag(mpmVec3(-2.0, 3.0, 0.5)), 1e-12)
    checkSvdCase(mpmMat3Cols(
      mpmVec3(1.2, -0.4, 0.7),
      mpmVec3(0.3, 2.1, -1.1),
      mpmVec3(-0.9, 0.5, 0.8),
    ), 1e-12)
    checkSvdCase(mpmMat3Cols(
      mpmVec3(1.2'f32, -0.4'f32, 0.7'f32),
      mpmVec3(0.3'f32, 2.1'f32, -1.1'f32),
      mpmVec3(-0.9'f32, 0.5'f32, 0.8'f32),
    ), 1e-5'f32)

  test "free-space APIC linear and angular momentum conservation":
    var cfg = defaultMpmConfig[float64](nx = 20, ny = 20, nz = 20, h = 0.05, gravity = zeroMpmVec3[float64]())
    cfg.boundaryPad = 0
    var core = initMpmCore(cfg)
    let mEl = core.addMaterial(mpmElastic[float64](5e4, 0.3))
    discard core.addParticleBox(
      mpmVec3(0.25, 0.42, 0.45), mpmVec3(0.35, 0.52, 0.55),
      mpmVec3(1.5, 0.0, 0.0), 1000.0, 0.025, mEl
    )
    discard core.addParticleBox(
      mpmVec3(0.45, 0.48, 0.45), mpmVec3(0.55, 0.58, 0.55),
      mpmVec3(-1.5, 0.0, 0.0), 1000.0, 0.025, mEl
    )
    let (p0, l0) = totalMpmMomentum(core)
    for _ in 0 ..< 25:
      core.stepMpmCore(1e-3)
    let (p1, l1) = totalMpmMomentum(core)
    check length(p1 - p0) < 1e-12
    check length(l1 - l0) < 1e-12

  test "constitutive models snow, sand, and von mises run cleanly":
    var cfg = defaultMpmConfig[float64](nx = 16, ny = 16, nz = 16, h = 0.05)
    var core = initMpmCore(cfg)
    let mSn = core.addMaterial(mpmSnow[float64](1e5, 0.2))
    let mSa = core.addMaterial(mpmSand[float64](1e5, 0.3, 30.0))
    let mVm = core.addMaterial(mpmVonMises[float64](1e5, 0.3, 1e3))
    discard core.addParticleSphere(mpmVec3(0.25, 0.35, 0.4), 0.06, mpmVec3(0.0, -2.0, 0.0), 400.0, 0.025, mSn)
    discard core.addParticleCylinder(mpmVec3(0.45, 0.15, 0.4), 0.05, 0.15, zeroMpmVec3[float64](), 1600.0, 0.025, mSa)
    discard core.addParticleBox(mpmVec3(0.55, 0.30, 0.35), mpmVec3(0.65, 0.40, 0.45), mpmVec3(0.0, -2.0, 0.0), 2000.0, 0.025, mVm)
    for _ in 0 ..< 20:
      core.stepMpmCore(1e-3)
    check totalMpmKineticEnergy(core) >= 0.0
    for p in core.particles:
      check classify(p.pos.x) != fcNan
      check classify(p.vel.y) != fcNan

# --- v1.1.0 ---

proc coreBits[T: SomeFloat](c: MpmCore[T]): seq[T] =
  ## Particle state that must replay bit-exactly.
  result = @[]
  for p in c.particles:
    result.add(p.pos.x); result.add(p.pos.y); result.add(p.pos.z)
    result.add(p.vel.x); result.add(p.vel.y); result.add(p.vel.z)
    for m in [p.C, p.F]:
      for col in [m.c0, m.c1, m.c2]:
        result.add(col.x); result.add(col.y); result.add(col.z)
    result.add(p.Jp)

proc stampRollbackCase[T: SomeFloat](kind: int; resetStamps: bool; spacing: T): tuple[equal, staleSeen: bool] =
  ## Run 30 steps, save, run 20 more, restore in place, perturb velocities
  ## (divergent replay) and compare with a fresh core given the same state + perturbation.
  var cfg = defaultMpmConfig[T](nx = 20, ny = 20, nz = 20, h = T(0.05))
  var core = initMpmCore(cfg)
  let m = case kind
    of 0: mpmElastic[T](T(5e4), T(0.3))
    of 1: mpmSnow[T](T(1.4e5), T(0.2))
    of 2: mpmSand[T](T(5e4), T(0.3), T(30))
    else: mpmVonMises[T](T(2e5), T(0.3), T(1e3))
  let mi = core.addMaterial(m)
  discard core.addParticleBox(mpmVec3(T(0.4), T(0.4), T(0.4)), mpmVec3(T(0.7), T(0.7), T(0.7)),
    mpmVec3(T(0.5), T(-1), T(0.2)), T(1000), spacing, mi, snapCount = true)
  for _ in 0 ..< 30: core.stepMpmCore(T(1.0 / 120.0))
  let saved = core
  for _ in 0 ..< 20: core.stepMpmCore(T(1.0 / 120.0))
  # in-place rollback into the advanced core
  var rolled = core
  rolled.particles = saved.particles
  rolled.particleTau = saved.particleTau
  rolled.tauDirty = saved.tauDirty
  rolled.stepStamp = saved.stepStamp
  if resetStamps: rolled.resetGridStamps()
  var fresh = saved
  fresh.resetGridStamps()
  for p in rolled.particles.mitems:
    p.vel = p.vel + mpmVec3(T(0.8), T(-1.5), T(0))
  for p in fresh.particles.mitems:
    p.vel = p.vel + mpmVec3(T(0.8), T(-1.5), T(0))
  for _ in 0 ..< 20:
    rolled.stepMpmCore(T(1.0 / 120.0))
    fresh.stepMpmCore(T(1.0 / 120.0))
  var stale = false
  for s in core.nodeStamp:
    if s == saved.stepStamp + 1'u32: stale = true
  (coreBits(rolled) == coreBits(fresh), stale)

suite "universal-mls-mpm3d-nim v1.1.0":
  test "resetGridStamps makes a divergent in-place rollback bit-equal to a fresh core":
    var staleAny = false
    var staleDiverged = false
    for kind in 0 .. 3:
      let a = stampRollbackCase[float64](kind, resetStamps = true, 0.05)
      let b = stampRollbackCase[float32](kind, resetStamps = true, 0.05f32)
      check a.equal
      check b.equal
      let c = stampRollbackCase[float64](kind, resetStamps = false, 0.05)
      let d = stampRollbackCase[float32](kind, resetStamps = false, 0.05f32)
      if c.staleSeen: staleAny = true
      if c.staleSeen and not c.equal: staleDiverged = true
      if d.staleSeen and not d.equal: staleDiverged = true
    # the trap is real: at least one stale-stamp case diverges without the reset
    check staleAny
    check staleDiverged
    var cfg = defaultMpmConfig[float64](nx = 4, ny = 4, nz = 4, h = 0.25)
    var core = initMpmCore(cfg)
    for i in 0 ..< core.nodeStamp.len: core.nodeStamp[i] = 7'u32
    core.activeNodes.add(3'i32)
    core.resetGridStamps()
    check core.activeNodes.len == 0
    for s in core.nodeStamp: check s == 0'u32

  test "snapCount gives 12^3 for a 0.3 m box at 0.025 m spacing (f32 and f64, several origins)":
    for o in [0.0, 0.3, 0.4, 0.123]:
      var c64 = initMpmCore(defaultMpmConfig[float64](nx = 40, ny = 40, nz = 40, h = 0.05))
      let n64 = c64.addParticleBox(mpmVec3(o, o, o), mpmVec3(o + 0.3, o + 0.3, o + 0.3),
        zeroMpmVec3[float64](), 1000.0, 0.025, 0, snapCount = true)
      let of32 = float32(o)
      var c32 = initMpmCore(defaultMpmConfig[float32](nx = 40, ny = 40, nz = 40, h = 0.05'f32))
      let n32 = c32.addParticleBox(mpmVec3(of32, of32, of32), mpmVec3(of32 + 0.3'f32, of32 + 0.3'f32, of32 + 0.3'f32),
        zeroMpmVec3[float32](), 1000.0'f32, 0.025'f32, 0, snapCount = true)
      check n64 == 12 * 12 * 12
      check n32 == 12 * 12 * 12

  test "default snapCount = false keeps the v1.0.0 counts":
    # Note 258 probe box: min (0.3, 0.4, 0.3), max (0.6, 0.7, 0.6)
    var c64 = initMpmCore(defaultMpmConfig[float64](nx = 40, ny = 40, nz = 40, h = 0.05))
    let n64 = c64.addParticleBox(mpmVec3(0.3, 0.4, 0.3), mpmVec3(0.6, 0.7, 0.6),
      zeroMpmVec3[float64](), 1000.0, 0.025, 0)
    var c32 = initMpmCore(defaultMpmConfig[float32](nx = 40, ny = 40, nz = 40, h = 0.05'f32))
    let n32 = c32.addParticleBox(mpmVec3(0.3'f32, 0.4'f32, 0.3'f32), mpmVec3(0.6'f32, 0.7'f32, 0.6'f32),
      zeroMpmVec3[float32](), 1000.0'f32, 0.025'f32, 0)
    var s64 = initMpmCore(defaultMpmConfig[float64](nx = 40, ny = 40, nz = 40, h = 0.05))
    let m64 = s64.addParticleBox(mpmVec3(0.3, 0.4, 0.3), mpmVec3(0.6, 0.7, 0.6),
      zeroMpmVec3[float64](), 1000.0, 0.025, 0, snapCount = true)
    var s32 = initMpmCore(defaultMpmConfig[float32](nx = 40, ny = 40, nz = 40, h = 0.05'f32))
    let m32 = s32.addParticleBox(mpmVec3(0.3'f32, 0.4'f32, 0.3'f32), mpmVec3(0.6'f32, 0.7'f32, 0.6'f32),
      zeroMpmVec3[float32](), 1000.0'f32, 0.025'f32, 0, snapCount = true)
    check n64 == 1331
    check n32 == 1584
    check m64 == 1728
    check m32 == 1728
