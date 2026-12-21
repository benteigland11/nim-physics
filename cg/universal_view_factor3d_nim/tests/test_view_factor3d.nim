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

suite "ViewFactor3D float64":
  runSuite[float64]()

suite "ViewFactor3D float32":
  runSuite[float32]()
