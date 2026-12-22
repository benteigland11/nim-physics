import std/[unittest, math]
import ../src/view_factor3d_lib

proc runSuite[T: SomeFloat]() =
  test "Parallel plates, concentric spheres, moving occlusion & pose-dirty cache":
    let rotId = vfIdentityQuat[T]()
    let rotFlip = vfQuatFromAxisAngle(vfVec3(T(1), T(0), T(0)), T(PI))
    var pSph = @[
      initSpherePatch[T](T(1.0), T(0.7), VfTransform[T](translation: vfVec3(T(0), T(0), T(0)), rotation: rotId), inwardFacing = false),
      initSpherePatch[T](T(2.0), T(0.3), VfTransform[T](translation: vfVec3(T(0), T(0), T(0)), rotation: rotId), inwardFacing = true),
    ]
    var eSph = initDynamicViewFactorEnclosure(pSph, closedEnclosure = true, raysPerPatch = 1024, sampler = qskRobertsR4)
    check eSph.refreshEnclosure()
    check not eSph.refreshEnclosure()
    check eSph.refreshCount == 1 and eSph.cacheHitCount == 1
    let fSph = eSph.viewFactorMatrix()
    check abs(float64(fSph[1]) - 1.0) < 3e-3
    check abs(float64(fSph[2]) - 0.25) < 3e-3
    check abs(float64(fSph[3]) - 0.75) < 3e-3

    var pBaf = @[
      initQuadPatch[T](T(0.5), T(0.5), T(0.9), VfTransform[T](translation: vfVec3(T(0), T(0), T(-0.5)), rotation: rotId), 0'i32),
      initQuadPatch[T](T(0.6), T(0.6), T(0.1), VfTransform[T](translation: vfVec3(T(0), T(0), T(-0.01)), rotation: rotFlip), 1'i32),
      initQuadPatch[T](T(0.6), T(0.6), T(0.1), VfTransform[T](translation: vfVec3(T(0), T(0), T(0.01)), rotation: rotId), 1'i32),
      initQuadPatch[T](T(0.5), T(0.5), T(0.9), VfTransform[T](translation: vfVec3(T(0), T(0), T(0.5)), rotation: rotFlip), 2'i32),
    ]
    var eBaf = initDynamicViewFactorEnclosure(pBaf, closedEnclosure = false, raysPerPatch = 512, sampler = qskHalton4D)
    check eBaf.refreshEnclosure()
    check eBaf.wMat[0 * 4 + 3] == T(0)
    eBaf.patches[1].worldXform.translation.x = T(2.0)
    eBaf.patches[2].worldXform.translation.x = T(2.0)
    check eBaf.refreshEnclosure()
    check eBaf.wMat[0 * 4 + 3] > T(0.1)

  test "v1.1.0: Woop-Benthin-Wald watertight triangle, 12-tri cube QMC & heterogeneous DDA":
    # Watertightness across shared diagonal of a unit square split into 2 CCW triangles
    let v0 = vfVec3(T(0), T(0), T(0))
    let v1 = vfVec3(T(1), T(0), T(0))
    let v2 = vfVec3(T(1), T(1), T(0))
    let v3 = vfVec3(T(0), T(1), T(0))
    var leaks = 0
    for k in 0 ..< 1000:
      let s = T(k + 1) / T(1001)
      let orig = vfVec3(s, s, T(1))
      let dir = vfVec3(T(0), T(0), T(-1))
      let h1 = intersectTriWatertight(v0, v1, v2, orig, dir, T(0), T(10))
      let h2 = intersectTriWatertight(v0, v2, v3, orig, dir, T(0), T(10))
      if not h1.hit and not h2.hit: inc leaks
    check leaks == 0

    # 12-triangle inward-facing unit cube: each face view factor to any other face == 0.2
    let c = [
      vfVec3(T(0), T(0), T(0)), vfVec3(T(1), T(0), T(0)),
      vfVec3(T(1), T(1), T(0)), vfVec3(T(0), T(1), T(0)),
      vfVec3(T(0), T(0), T(1)), vfVec3(T(1), T(0), T(1)),
      vfVec3(T(1), T(1), T(1)), vfVec3(T(0), T(1), T(1)),
    ]
    let faces = [
      (0, 1, 2, 3), # z=0 (+z inward)
      (4, 7, 6, 5), # z=1 (-z inward)
      (0, 4, 5, 1), # y=0 (+y inward)
      (3, 2, 6, 7), # y=1 (-y inward)
      (0, 3, 7, 4), # x=0 (+x inward)
      (1, 5, 6, 2), # x=1 (-x inward)
    ]
    var cubeTris: seq[RadiativePatch[T]]
    for fi, f in faces:
      cubeTris.add(initTrianglePatch(c[f[0]], c[f[1]], c[f[2]], T(0.8), int32(fi)))
      cubeTris.add(initTrianglePatch(c[f[0]], c[f[2]], c[f[3]], T(0.8), int32(fi)))
    var eCube = initDynamicViewFactorEnclosure(cubeTris, closedEnclosure = true, raysPerPatch = 1024, sampler = qskHalton4D)
    check eCube.refreshEnclosure()
    let fMat = eCube.viewFactorMatrix()
    var sumFace = 0.0
    for j in 2 ..< 12:
      sumFace += 0.5 * (float64(fMat[0 * 12 + j]) + float64(fMat[1 * 12 + j]))
    check abs(sumFace - 1.0) < 1e-6

    # Heterogeneous 3D Amanatides-Woo DDA telescoping check: trans + sumAlpha == 1
    var grid = initVoxelMediaGrid[T](4, 4, 4, 2, vfVec3(T(0), T(0), T(0)), vfVec3(T(1), T(1), T(1)))
    for k in 0 ..< grid.kappa.len:
      grid.kappa[k] = if (k and 1) == 0: T(0.5) else: T(2.5)
      grid.zoneId[k] = int32(k and 1)
    var zAlpha = [0.0, 0.0]
    let dda = ddaAccumulateRay(grid, vfVec3(T(0.1), T(0.2), T(0.05)), vfVec3(T(0.57735027), T(0.57735027), T(0.57735027)), T(1.5), zAlpha, 2)
    check abs(dda.trans + dda.sumAlpha - 1.0) < 1e-13
    check abs((zAlpha[0] + zAlpha[1]) - dda.sumAlpha) < 1e-13


  test "v1.2.0: multi-band scattering DDA telescoping, pure-scattering zero heating & specular reflection":
    var g = initVoxelMediaGrid[T](4, 4, 4, 2, vfVec3(T(0), T(0), T(0)), vfVec3(T(1), T(1), T(1)))
    g.sigmaScat = newSeq[T](64)
    for k in 0 ..< 64:
      g.kappa[k] = T(0.0)
      g.sigmaScat[k] = T(1.5)
      g.zoneId[k] = int32(k and 1)
    var kB: array[VfMaxWsggBands, float64]
    kB[0] = 0.0; kB[1] = 0.45; kB[2] = 7.1; kB[3] = 120.0
    var bT: array[VfMaxWsggBands, float64]
    var bZ: array[VfMaxWsggBands, array[VfMaxParticipatingZones, float64]]
    var bS: array[VfMaxWsggBands, float64]
    for b in 0 ..< 4: bT[b] = 1.0
    ddaAccumulateRayMultiBandScatter(g, vfVec3(T(0.1), T(0.2), T(0.05)), vfVec3(T(0.57735027), T(0.57735027), T(0.57735027)), T(1.2), kB, 3, bT, bZ, bS)
    for b in 0 ..< 4:
      check bZ[b][0] == 0.0 and bZ[b][1] == 0.0
      check bS[b] > 0.5
      check abs(bT[b] + bS[b] - 1.0) < 1e-13
    let r = reflectSpecularDir(vfVec3(T(0), T(0), T(-1)), vfVec3(T(0), T(0), T(1)))
    check abs(float64(r.z) - 1.0) < 1e-6


  test "v1.3.0: Rough-specular GGX/Beckmann Heitz micro-walk & band-0-inclusive continuum DDA":
    check abs(erf(erfinvApprox(0.75)) - 0.75) < 1e-14
    check smithLambdaBeckmann(0.25, 0.6) >= 0.0 and smithLambdaGgx(0.25, 0.6) >= 0.0
    var rng = 0x123456789abcdef0'u64
    let wo = vfVec3(0.5, 0.0, 0.8660254037844386)
    let rG = sampleHeitzMicroWalkLocal(wo, 0.6, mnkGgx, rng)
    let rB = sampleHeitzMicroWalkLocal(wo, 0.6, mnkBeckmann, rng)
    check rG.wiLocal.z > 0.0 and rB.wiLocal.z > 0.0
    var g = initVoxelMediaGrid[T](2, 2, 2, 1, vfVec3(T(0), T(0), T(0)), vfVec3(T(1), T(1), T(1)))
    g.kappaCont = newSeq[T](8)
    for k in 0 ..< 8: g.kappaCont[k] = T(0.8)
    var kB: array[VfMaxWsggBands, float64]
    kB[0] = 0.0; kB[1] = 0.45
    var bT: array[VfMaxWsggBands, float64]
    var bZ: array[VfMaxWsggBands, array[VfMaxParticipatingZones, float64]]
    var bS: array[VfMaxWsggBands, float64]
    bT[0] = 1.0; bT[1] = 1.0
    ddaAccumulateRayMultiBandScatter(g, vfVec3(T(0.5), T(0.5), T(0.01)), vfVec3(T(0), T(0), T(1)), T(0.98), kB, 1, bT, bZ, bS)
    check abs(bZ[0][0] - (1.0 - exp(-0.8 * 0.98))) < (when T is float32: 1e-5 else: 1e-11)

suite "ViewFactor3D float64":
  runSuite[float64]()

suite "ViewFactor3D float32":
  runSuite[float32]()

suite "Slice 33 Anisotropic Fresnel Microfacets (v1.4.0)":
  test "Fresnel dielectric/conductor continuity and grazing limit":
    for i in 1 .. 20:
      let mu = float64(i) / 20.0
      let fd = evalFresnelF64(fmkDielectric, mu, 0.0, 1.5, 0.0)
      let fc = evalFresnelF64(fmkConductor, mu, 0.0, 1.5, 0.0)
      check abs(fd - fc) < 1e-14
    check abs(evalFresnelF64(fmkConductor, 0.0, 0.0, 2.8, 4.0) - 1.0) < 1e-14
    check abs(evalFresnelF64(fmkDielectric, 0.0, 0.0, 1.5, 0.0) - 1.0) < 1e-14

  test "Anisotropic 16:1 GGX lobe stretching":
    var rng = 123456789'u64
    var sx2 = 0.0
    var sy2 = 0.0
    let nSamp = 4000
    for _ in 0 ..< nSamp:
      let res = sampleAnisoFresnelMicroWalkLocal(
        vfVec3(0.0, 0.0, 1.0), 0.04, 0.64, mnkGgx, fmkConductor, 0.0, 2.8, 4.0, rng
      )
      sx2 += res.wiLocal.x * res.wiLocal.x
      sy2 += res.wiLocal.y * res.wiLocal.y
      check res.fresnelWeight >= 0.0 and res.fresnelWeight <= 1.0
    check sy2 / max(sx2, 1e-30) > 20.0

  test "Slice 34: cancellation-free Fresnel far-IR metal, soot fouling & spectral micro-walk":
    let (r32, e32) = evalFresnelExact[float32](fmkConductor, 0.7'f32, 0.0'f32, 0.05'f32, 80.0'f32)
    let (_, e64) = evalFresnelExact[float64](fmkConductor, 0.7, 0.0, 0.05, 80.0)
    check abs(float64(e32) - e64) / e64 < 1e-6
    check abs(float64(r32) + float64(e32) - 1.0) < 1e-6
    let (rFoul, eFoul) = evalSootFouledOptics(0.98, 0.08, 0.8, 1.0e6, 2.0e-6)
    check abs(rFoul + eFoul - 1.0) < 1e-14
    check eFoul > 0.80
    var rng = 42'u64
    let bands = [
      SpectralBandOptics[float64](fresnelKind: fmkConductor, eta: 0.47, k: 2.83, rho0: 0.0, epsBase: 1.0),
      SpectralBandOptics[float64](fresnelKind: fmkConductor, eta: 14.0, k: 75.0, rho0: 0.0, epsBase: 1.0),
    ]
    let res = sampleAnisoSpectralMicroWalkLocal(vfVec3(0.0, 0.0, 1.0), 0.15, 0.35, mnkGgx, bands, rng)
    check res.fresnelWeights[1] > res.fresnelWeights[0]
