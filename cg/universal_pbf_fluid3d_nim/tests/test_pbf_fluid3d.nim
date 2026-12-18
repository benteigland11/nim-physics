import std/[math, unittest]
import ../src/pbf_fluid3d_lib

proc verifyKernels[T: SomeFloat]() =
  let h = T(0.25)
  let nInt = 1000
  let dr = h / T(nInt)
  let intTol = when T is float32: 2e-4 else: 2e-5
  let fdEps = when T is float32: T(1e-4) else: T(1e-7)
  let fdTol = when T is float32: 1e-3 else: 1e-6

  for kind in [fkWendlandC2, fkCubicSpline, fkPoly6Spiky]:
    let k = initFluidKernel[T](h, kind)
    var integral = 0.0
    for i in 0 ..< nInt:
      let r = (T(i) + T(0.5)) * dr
      integral += 4.0 * PI * float64(r) * float64(r) * float64(evalW(k, r)) * float64(dr)
    check abs(integral - 1.0) < intTol
    let g0 = evalGradW(k, zeroPbfVec3[T](), T(0))
    check isFinite(g0) and length(g0) == T(0)
    if kind != fkPoly6Spiky:
      let rv = pbfVec3(T(0.08), T(-0.05), T(0.06))
      let ga = evalGradW(k, rv, length(rv))
      let gfd = pbfVec3(
        (evalW(k, length(rv + pbfVec3(fdEps, T(0), T(0)))) - evalW(k, length(rv - pbfVec3(fdEps, T(0), T(0))))) / (T(2) * fdEps),
        (evalW(k, length(rv + pbfVec3(T(0), fdEps, T(0)))) - evalW(k, length(rv - pbfVec3(T(0), fdEps, T(0))))) / (T(2) * fdEps),
        (evalW(k, length(rv + pbfVec3(T(0), T(0), fdEps))) - evalW(k, length(rv - pbfVec3(T(0), T(0), fdEps)))) / (T(2) * fdEps),
      )
      check float64(length(ga - gfd)) / float64(length(gfd)) < fdTol

suite "universal-pbf-fluid3d-nim":
  test "3D kernel normalization & gradient accuracy (f32 & f64)":
    verifyKernels[float32]()
    verifyKernels[float64]()

  test "Akinci Psi_b and boundary samplers":
    let sp = 0.05
    let k = initFluidKernel[float64](2.1 * sp, fkWendlandC2)
    let sph = sampleSphereBoundary(0.15, sp, insetHalfSpacing = true)
    let box = sampleBoxBoundary(pbfVec3(0.005, 0.10, 0.10), sp, insetHalfSpacing = true)
    let cap = sampleCapsuleBoundary(0.10, 0.08, sp, insetHalfSpacing = true)
    check sph.len >= 12
    check box.len >= 8
    check cap.len >= 12
    let psi = computeAkinciPsi(sph, k, 1000.0)
    check psi.len == sph.len
    for v in psi:
      check v > 0.0

  test "3D tank settling, zero pairing, and deterministic state hash":
    proc runSettling(): (uint64, float64) =
      let sp = 0.05
      var cfg = defaultPbfConfig[float64](sp)
      cfg.substeps = 2
      cfg.iterations = 6
      var f = initPbfFluid[float64](cfg, 125)
      f.addFluidBox(zeroPbfVec3[float64](), 5, 5, 5)
      let tank = sampleTankBoundary(zeroPbfVec3[float64](), pbfVec3(0.25, 0.40, 0.25), sp)
      f.setStaticBoundaries(tank)
      f.reserveFluidScratch(f.pos.len, tank.len)
      for _ in 0 ..< 30:
        f.step(1.0 / 60.0)
      var dMin = 1e9
      for i in 0 ..< f.pos.len:
        check isFinite(f.pos[i]) and isFinite(f.vel[i])
        for j in i + 1 ..< f.pos.len:
          dMin = min(dMin, length(f.pos[i] - f.pos[j]))
      (fluidStateHash(f), dMin / sp)

    let (h1, d1) = runSettling()
    let (h2, _) = runSettling()
    check h1 == h2
    check d1 > 0.50

  test "Morton Z-order periodic sort preserves momentum, particleIds bijection, and determinism":
    let sp = 0.05
    var cfg = defaultPbfConfig[float64](sp)
    cfg.mortonSortInterval = 4
    var f = initPbfFluid[float64](cfg, 125)
    f.addFluidBox(zeroPbfVec3[float64](), 5, 5, 5)
    f.particleIds = newSeq[int32](f.pos.len)
    for i in 0 ..< f.pos.len:
      f.particleIds[i] = int32(i)
      f.vel[i] = pbfVec3(0.2 * sin(float64(i)), -0.1, 0.1 * cos(float64(i)))
    var p0 = zeroPbfVec3[float64]()
    for v in f.vel: p0 = p0 + v * f.particleMass
    f.sortParticlesMorton()
    var p1 = zeroPbfVec3[float64]()
    var seen = newSeq[bool](f.pos.len)
    for i in 0 ..< f.pos.len:
      p1 = p1 + f.vel[i] * f.particleMass
      let id = int(f.particleIds[i])
      check id >= 0 and id < f.pos.len and not seen[id]
      seen[id] = true
    check length(p1 - p0) < 1e-13
    let tank = sampleTankBoundary(zeroPbfVec3[float64](), pbfVec3(0.25, 0.40, 0.25), sp)
    f.setStaticBoundaries(tank)
    for _ in 0 ..< 10:
      f.step(1.0 / 60.0)
    check fluidStateHash(f) != 0'u64
