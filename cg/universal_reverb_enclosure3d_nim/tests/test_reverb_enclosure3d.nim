import std/[unittest, math]
import reverb_enclosure3d_lib

suite "ReverbEnclosure3D":
  test "Paris 1928 statistical absorption limits and matched peak":
    let aRigid = evalParisStatAbsorption(1e12, 1.5e6)
    let aFree = evalParisStatAbsorption(1e-12, 1.5e6)
    let aMatch = evalParisStatAbsorption(1.5e6, 1.5e6)
    let aMatchExact = 8.0 * (1.5 - 2.0 * ln(2.0))
    check aRigid < 2e-5
    check aFree < 1e-15
    check abs(aMatch - aMatchExact) < 1e-14

  test "Shoebox metrics, diffuse tank conservation, and Schroeder T20 (float64 & float32)":
    template runFor(T: typedesc) =
      var box = ShoeboxEnclosure[T](
        bMin: reverbVec3(T(0), T(0), T(0)),
        bMax: reverbVec3(T(4), T(3), T(2.5)),
      )
      for f in 0 ..< 6:
        box.faces[f] = makeUniformWallMat[T](T(0.20), T(0.30))
      let met = computeShoeboxReverbMetrics(box, 1, [343.0], [413.0], [0.0])
      check met.rt60Eyring[0] > 0.30 and met.rt60Eyring[0] < 0.45
      check met.rt60Eyring[0] < met.rt60Sabine[0]
      check imageSourceCount(2) == 25
      check imageSourceCount(8) == 833

      let dtBin = 0.001
      var tank = initDiffuseReverbTank(1, [met.gammaDecay[0]], dtBin)
      injectDiffuseEnergy(tank, 0, 100.0)
      var ir = newSeq[float64](3000)
      for k in 0 ..< 3000:
        ir[k] = stepDiffuseTankBin(tank, 0)
      let tankErr = abs((tank.totalDrained[0] + tank.energy[0]) - tank.totalInjected[0]) / tank.totalInjected[0]
      check tankErr < 1e-14
      let sch = computeSchroederMetrics(ir, dtBin, 0)
      check sch.valid
      check abs(sch.t20 - met.rt60Eyring[0]) / met.rt60Eyring[0] < 0.02
      check sch.r2T20 > 0.99999

    runFor(float64)
    runFor(float32)

  test "Folded path length equals unfolded image distance and stays inside box":
    let bMin = reverbVec3(0.0, 0.0, 0.0)
    let bMax = reverbVec3(4.0, 3.0, 2.5)
    let src = reverbVec3(1.0, 1.2, 0.8)
    let rcv = reverbVec3(3.1, 2.2, 1.9)
    var pts: array[MaxFoldedWaypoints, ReverbVec3[float64]]
    let nPts = buildShoeboxFoldedPath(src, rcv, bMin, bMax, 1, -1, 1, pts)
    check nPts == 5
    var segLen = 0.0
    for i in 0 ..< nPts - 1:
      segLen += rvLen(pts[i + 1] - pts[i])
      check pts[i].x >= -1e-9 and pts[i].x <= 4.0 + 1e-9
      check pts[i].y >= -1e-9 and pts[i].y <= 3.0 + 1e-9
      check pts[i].z >= -1e-9 and pts[i].z <= 2.5 + 1e-9
    let sImg = reverbVec3(
      mirrorCoord1D(src.x, bMin.x, bMax.x, 1),
      mirrorCoord1D(src.y, bMin.y, bMax.y, -1),
      mirrorCoord1D(src.z, bMin.z, bMax.z, 1),
    )
    check abs(segLen - rvLen(rcv - sImg)) < 1e-12

  test "Borish planar baffle occlusion hit and miss":
    let baffle = AcousticWallPatch[float64](
      center: reverbVec3(1.5, 1.0, 1.0),
      normal: reverbVec3(1.0, 0.0, 0.0),
      tangentU: reverbVec3(0.0, 1.0, 0.0),
      tangentV: reverbVec3(0.0, 0.0, 1.0),
      halfU: 0.5,
      halfV: 0.5,
      mat: makeUniformWallMat[float64](0.1, 0.0),
      occluderOnly: true,
    )
    var tHit = 0.0
    var pHit = reverbVec3(0.0, 0.0, 0.0)
    check rayIntersectsQuadPatch(reverbVec3(0.5, 1.0, 1.0), reverbVec3(2.5, 1.0, 1.0), baffle, tHit, pHit)
    check not rayIntersectsQuadPatch(reverbVec3(0.5, 2.5, 1.0), reverbVec3(2.5, 2.5, 1.0), baffle, tHit, pHit)

  test "effective vibro-acoustic wall absorption":
    check abs(evalEffectiveVibroWallAlpha(0.2, 0.0) - 0.2) < 1e-15
    check abs(evalEffectiveVibroWallAlpha(0.2, 0.01) - (1.0 - 0.8 * 0.99)) < 1e-15
    check evalEffectiveVibroWallAlpha(0.0, 1.0) == 1.0
    check evalEffectiveVibroWallAlpha(-1.0, 2.0) == 1.0
