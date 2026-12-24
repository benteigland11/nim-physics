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
