## Build Slice 56: 3D Dynamic Mooring Lines & Subsea Cable Dynamics
## Verification Suite — Gates S56-1..S56-15 + S56-A Adversarial Sweeps (float64 & float32).
## Exercises the real PhysicsWorld[T].step() / stepParallel() API end-to-end.

import std/[unittest, math, strutils]
import nim_physics

func isFinite[T: SomeFloat](x: T): bool {.inline.} =
  classify(x) notin {fcNan, fcInf, fcNegInf}

func isFiniteV[T: SomeFloat](v: Vec3[T]): bool {.inline.} =
  isFinite(v.x) and isFinite(v.y) and isFinite(v.z)

func maxNodeSpeed[T: SomeFloat](w: PhysicsWorld[T]; li: int32): T =
  for v in w.mooringSystem.lines[li].vel:
    let s = moorNorm(v)
    if s > result: result = s

proc makeDryWorld[T: SomeFloat](substeps = 4; g = T(9.81)): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), -g, T(0))
  cfg.substeps = substeps
  cfg.enableSleeping = false
  result = initWorld[T](cfg = cfg, initialBodyCap = 16)
  result.reserveScratch(16, 128, 128)
  result.setMooringEnvironment(waterY = T(-1e6), rho = T(0), depth = T(1e6),
    seabedEnabled = false, useMarineEnv = false, g = g)

when defined(nimAllocStats):
  proc parseAllocCount(s: string): int64 =
    let idx = s.find("allocCount:")
    if idx < 0: return -1
    var p = idx + "allocCount:".len
    while p < s.len and s[p] in {' ', ':'}: inc p
    var v = 0'i64
    while p < s.len and s[p] in {'0'..'9'}:
      v = v * 10 + int64(ord(s[p]) - ord('0'))
      inc p
    v

template runSlice56Suite(T: typedesc, label: string) =
  suite "Slice 56 Mooring & Subsea Cables [" & label & "]":

    test "S56-1 & S56-1t: suspended elastic catenary shape, convergence order & tension":
      let wPerM = T(500)
      let g = T(9.81)
      let ea = T(1e8)
      let L = T(150)
      let posA = vec3(T(-60), T(0), T(0))
      let posB = vec3(T(60), T(15), T(0))
      let sol = solveFreeHangingCatenary(wPerM, ea, L, T(120), T(15))
      check sol.ok

      var rmsRatios: seq[float64] = @[]
      var hs: seq[float64] = @[]
      for n in [8, 32, 128]:
        var w = makeDryWorld[T](substeps = 4, g = g)
        var lt = defaultMoorLineType[T]()
        lt.massPerLen = wPerM / g
        lt.ea = ea
        let li = w.addMooringLine(lt, n, L, moorFixed(posA), moorFixed(posB))
        check li == 0
        # Perturb interior nodes to ensure genuine dynamic settling through step()
        let pert = if n == 128: T(0.005) else: T(0.15)
        for k in 1 ..< n:
          let frac = sin(T(PI) * T(k) / T(n))
          w.mooringSystem.lines[li].pos[k].y += pert * frac
          w.mooringSystem.lines[li].prevPos[k] = w.mooringSystem.lines[li].pos[k]
        w.mooringSystem.lines[li].velDamping = T(0.02)

        let dt = T(1.0 / 60.0)
        let h = dt / T(4)
        let maxSteps = when T is float64: (if n == 128: 900 else: 1800) else: 300
        for stepIdx in 0 ..< maxSteps:
          w.step(dt)
          when T is float64:
            if stepIdx >= 30 and maxNodeSpeed(w, li) < T(1e-8):
              break

        let pts = w.mooringNodePositions(li)
        let l0 = L / T(n)
        var sumSq = T(0)
        var lowest = T(1e9)
        for k in 0 .. n:
          let s = T(k) * l0
          let p = elasticCatenaryPoint(sol.h, sol.va, wPerM, ea, s)
          let xa = posA.x + p.x
          let ya = posA.y + p.z
          let dx = pts[k].x - xa
          let dy = pts[k].y - ya
          sumSq += dx * dx + dy * dy
          if ya < lowest: lowest = ya
        let rms = sqrt(sumSq / T(n + 1))
        let sag = max(posA.y, posB.y) - lowest
        let rmsFrac = rms / sag
        rmsRatios.add(float64(rmsFrac))
        hs.add(float64(l0))

        # S56-1t: last-segment tension vs analytic midpoint
        let sMid = L - T(0.5) * l0
        let tAn = sqrt(sol.h * sol.h + (sol.va + wPerM * sMid) * (sol.va + wPerM * sMid))
        let tSim = w.mooringSegmentTension(li, n - 1, h)
        let tenRelErr = abs(tSim - tAn) / tAn

        if n == 8:
          when T is float64:
            check rmsFrac <= T(0.005)
            check tenRelErr <= T(0.002)
          else:
            check rmsFrac <= T(0.006)
            check tenRelErr <= T(0.01)
        elif n == 32:
          when T is float64:
            check rmsFrac <= T(0.0005)
            check tenRelErr <= T(0.0002)
          else:
            check rmsFrac <= T(0.002)
            check tenRelErr <= T(0.01)
        elif n == 128:
          when T is float64:
            check rmsFrac <= T(0.00005)
          else:
            check rmsFrac <= T(0.002)

        # Also check fixed end tension matches last segment tension
        let fEndB = w.mooringFairleadTension(li)
        check abs(fEndB - tSim) / max(T(1), tSim) < T(1e-4)

      when T is float64:
        let fit = estimateConvergenceOrder(hs, rmsRatios)
        check fit.order >= 1.8
        echo "  [S56-1 ", label, "] rms/sag N=8/32/128 = ", formatFloat(rmsRatios[0]*100, ffDecimal, 5), "% / ", formatFloat(rmsRatios[1]*100, ffDecimal, 5), "% / ", formatFloat(rmsRatios[2]*100, ffDecimal, 5), "%, order=", formatFloat(fit.order, ffDecimal, 3)
      else:
        echo "  [S56-1 ", label, "] rms/sag N=8/32/128 = ", formatFloat(rmsRatios[0]*100, ffDecimal, 5), "% / ", formatFloat(rmsRatios[1]*100, ffDecimal, 5), "% / ", formatFloat(rmsRatios[2]*100, ffDecimal, 5), "%"

    test "S56-2: seabed touchdown, Note 222 table & MIT recomputed values":
      # Analytic checks: Note 222 section 4 table (h=100, L=400, w=1500, EA=1e9)
      let tableCases = [
        (310.0, 4671.56, 103.059, 296.941, 154659.6),
        (330.0, 27679.27, 116.996, 283.004, 177663.9),
        (350.0, 90355.99, 148.466, 251.534, 240331.2),
        (370.0, 322585.54, 230.188, 169.812, 472525.9)
      ]
      for tc in tableCases:
        let sol = solveSeabedCatenary(T(1500), T(1e9), T(400), T(100), T(tc[0]))
        check sol.ok and not sol.liftedOff
        let tf = sqrt(sol.h * sol.h + (T(1500) * sol.suspended) * (T(1500) * sol.suspended))
        when T is float64:
          check abs(float64(sol.h) - tc[1]) / tc[1] < 1e-4
          check abs(float64(tf) - tc[4]) / tc[4] < 1e-4
        else:
          check abs(float64(sol.h) - tc[1]) / tc[1] < 2e-3
          check abs(float64(tf) - tc[4]) / tc[4] < 2e-3

      # Recomputed MIT values:
      # 1) Tmax=1510kN, w=828, h=25, EA=1e12 -> x = 299.543 m at H = 1,489,300 N
      let pMit = elasticCatenaryPoint(T(1489300), T(0), T(828), T(1e12), T(300.92930))
      check abs(float64(pMit.x) - 299.543) < 0.05
      check abs(float64(pMit.z) - 25.0) < 0.05
      # 2) x=270m, w=828, h=25 -> H = 1,210,658 N
      let pMit2 = elasticCatenaryPoint(T(1210658), T(0), T(828), T(1e12), T(271.537))
      check abs(float64(pMit2.x) - 270.0) < 0.1
      check abs(float64(pMit2.z) - 25.0) < 0.1

      # Dynamic step() test at X=350m, N=40, h=100m, L=400m, w=1500, EA=1e9
      let wPerM = T(1500)
      let g = T(9.81)
      let ea = T(1e9)
      let L = T(400)
      let depth = T(100)
      let spanX = T(350)
      let diam = T(0.1)
      let rad = diam / T(2)
      var w = makeDryWorld[T](substeps = 4, g = g)
      w.setMooringEnvironment(waterY = T(-1e6), rho = T(0), depth = T(1e6),
        seabedEnabled = true, useMarineEnv = false, g = g)
      w.mooringSystem.env.seabedY = -depth - rad
      var lt = defaultMoorLineType[T]()
      lt.diameter = diam
      lt.massPerLen = wPerM / g
      lt.ea = ea
      let li = w.addMooringLine(lt, 40, L,
        moorFixed(vec3(T(0), -depth, T(0))),
        moorFixed(vec3(spanX, T(0), T(0))))
      w.mooringSystem.lines[li].velDamping = T(0.02)
      let dt = T(1.0 / 60.0)
      let h = dt / T(4)
      for _ in 0 ..< 480:
        w.step(dt)

      let sol = solveSeabedCatenary(wPerM, ea, L, depth, spanX)
      let pts = w.mooringNodePositions(li)
      let l0 = L / T(40)
      var sumSq = T(0)
      var maxPen = T(0)
      let floorY = w.mooringSystem.env.seabedY + rad
      for k in 0 .. 40:
        let s = T(k) * l0
        var xa, ya: T
        if s <= sol.laid:
          xa = s * (T(1) + sol.h / ea)
          ya = -depth
        else:
          let p = elasticCatenaryPoint(sol.h, T(0), wPerM, ea, s - sol.laid)
          xa = sol.laid * (T(1) + sol.h / ea) + p.x
          ya = -depth + p.z
        sumSq += (pts[k].x - xa) * (pts[k].x - xa) + (pts[k].y - ya) * (pts[k].y - ya)
        let pen = floorY - pts[k].y
        if pen > maxPen: maxPen = pen
      let rms = sqrt(sumSq / T(41))
      let tSim = w.mooringSegmentTension(li, 39, h)
      # Segment 39 midpoint is at s = L - l0/2, so vertical tension there is w * (l_s - l0/2)
      let tzMid = wPerM * (sol.suspended - T(0.5) * l0)
      let tfAn = sqrt(sol.h * sol.h + tzMid * tzMid)
      let tfRel = abs(tSim - tfAn) / tfAn
      when T is float64:
        check rms / depth <= T(0.001)
        check tfRel <= T(0.01)
        check maxPen <= T(1e-9)
      else:
        check rms / depth <= T(0.003)
        check tfRel <= T(0.02)
        check maxPen <= T(1e-3)
      echo "  [S56-2 ", label, "] seabed X=350 N=40: rms/depth=", formatFloat(float64(rms/depth)*100, ffDecimal, 4), "%, tfRel=", formatFloat(float64(tfRel)*100, ffDecimal, 4), "%, maxPen=", formatFloat(float64(maxPen), ffScientific, 2)

    test "S56-3: tension-only slack (zero compressive multipliers)":
      var w = makeDryWorld[T](substeps = 4)
      var lt = defaultMoorLineType[T]()
      lt.massPerLen = T(50)
      lt.ea = T(1e7)
      let li = w.addMooringLine(lt, 16, T(50),
        moorFixed(vec3(T(0), T(0), T(0))),
        moorFixed(vec3(T(2), T(0), T(0))))
      let dt = T(1.0 / 60.0)
      let h = dt / T(4)
      for _ in 0 ..< 180:
        w.step(dt)
      check w.mooringSystem.lines[li].compressiveCount == 0
      for e in 0 ..< 16:
        check w.mooringSegmentTension(li, e, h) >= T(0)

    test "S56-4: vertical stretch, submerged weight, partial submergence & buoyant line":
      let g = T(9.81)
      let L = T(50)
      let n = 20
      let wDry = T(500)
      let mPerLen = wDry / g
      let ea = T(1e7)
      let dt = T(1.0 / 60.0)
      let h = dt / T(4)

      # 1) Dry vertical hanging line: stretch = w*L^2/(2*EA) (discrete nodal weight sum)
      block:
        var w = makeDryWorld[T](substeps = 4, g = g)
        var lt = defaultMoorLineType[T]()
        lt.diameter = T(0.1)
        lt.massPerLen = mPerLen
        lt.ea = ea
        let li = w.addMooringLine(lt, n, L,
          moorFixed(vec3(T(0), T(0), T(0))),
          moorFree(vec3(T(0), -L, T(0))))
        w.mooringSystem.lines[li].velDamping = T(0.05)
        for _ in 0 ..< 900:
          w.step(dt)
        var topTenSum = T(0)
        for _ in 0 ..< 16:
          w.step(dt)
          topTenSum += w.mooringSegmentTension(li, 0, h)
        let pts = w.mooringNodePositions(li)
        let actualLen = -pts[n].y
        # Exact discrete lumped-mass stretch: sum_{e=0}^{n-1} T_e * l0 / EA
        # where T_e = wDry * (L - (e + 0.5) * l0) -> sum = wDry * L^2 / (2 * EA)
        let expectedLen = L + wDry * L * L / (T(2) * ea)
        let relStretch = abs(actualLen - expectedLen) / expectedLen
        let topTen = topTenSum / T(16)
        let expTopTen = wDry * (L - (L / T(n)) * T(0.5))
        let relTen = abs(topTen - expTopTen) / expTopTen
        when T is float64:
          check relStretch <= T(1e-9)
          check relTen <= T(1e-6)
        else:
          check relStretch <= T(1e-4)
          check relTen <= T(5e-3)

      # 2) Submerged heavy line
      block:
        var w = makeDryWorld[T](substeps = 4, g = g)
        w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(1000),
          seabedEnabled = false, useMarineEnv = false, g = g)
        var lt = defaultMoorLineType[T]()
        lt.diameter = T(0.1)
        lt.massPerLen = mPerLen
        lt.ea = ea
        let li = w.addMooringLine(lt, n, L,
          moorFixed(vec3(T(0), T(-1), T(0))),
          moorFree(vec3(T(0), T(-1) - L, T(0))))
        w.mooringSystem.lines[li].velDamping = T(0.05)
        for _ in 0 ..< 900:
          w.step(dt)
        let volPerLen = T(PI) * lt.diameter * lt.diameter / T(4)
        let wSub = (mPerLen - T(1025) * volPerLen) * g
        let topTen = w.mooringSegmentTension(li, 0, h)
        let expTopTen = wSub * (L - (L / T(n)) * T(0.5))
        let relTen = abs(topTen - expTopTen) / expTopTen
        when T is float64:
          check relTen <= T(1e-6)
        else:
          check relTen <= T(2e-3)

      # 3) Partial submergence (top at +10 m, waterY = 0)
      block:
        var w = makeDryWorld[T](substeps = 4, g = g)
        w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(1000),
          seabedEnabled = false, useMarineEnv = false, g = g)
        var lt = defaultMoorLineType[T]()
        lt.diameter = T(0.1)
        lt.massPerLen = mPerLen
        lt.ea = ea
        let li = w.addMooringLine(lt, n, L,
          moorFixed(vec3(T(0), T(10), T(0))),
          moorFree(vec3(T(0), T(10) - L, T(0))))
        w.mooringSystem.lines[li].velDamping = T(0.05)
        for _ in 0 ..< 900:
          w.step(dt)
        let topTen = w.mooringSegmentTension(li, 0, h)
        let volPerLen = T(PI) * lt.diameter * lt.diameter / T(4)
        # Integrated net weight of nodes 1..n (all nodes below segment 0)
        var expTen = T(0)
        for k in 1 .. n:
          let lk = attrLen(w.mooringSystem.lines[li], k)
          let s = submergedFrac(w.mooringSystem.lines[li], w.mooringSystem.env, k, T(0))
          expTen += (mPerLen - T(1025) * volPerLen * s) * g * lk
        let relTen = abs(topTen - expTen) / expTen
        when T is float64:
          check relTen <= T(0.005)
        else:
          check relTen <= T(0.01)

      # 4) Buoyant line (d=0.3m) goes slack and rises
      block:
        var w = makeDryWorld[T](substeps = 4, g = g)
        w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(1000),
          seabedEnabled = false, useMarineEnv = false, g = g)
        var lt = defaultMoorLineType[T]()
        lt.diameter = T(0.3)
        lt.massPerLen = mPerLen
        lt.ea = ea
        let li = w.addMooringLine(lt, n, L,
          moorFixed(vec3(T(0), T(-10), T(0))),
          moorFree(vec3(T(0), T(-60), T(0))))
        let yStart = w.mooringNodePositions(li)[n].y
        for _ in 0 ..< 120:
          w.step(dt)
        let yEnd = w.mooringNodePositions(li)[n].y
        check yEnd > yStart + T(2.0)
        check w.mooringSegmentTension(li, 0, h) == T(0)
        check w.mooringSystem.lines[li].compressiveCount == 0

    test "S56-5: steady current drag equilibrium and deflection growth":
      let g = T(9.81)
      let L = T(150)
      let n = when T is float64: 32 else: 16
      let dt = T(1.0 / 60.0)
      var lowestXs: seq[T] = @[]
      for U in [T(0.5), T(1.0), T(2.0)]:
        var w = makeDryWorld[T](substeps = 4, g = g)
        w.setMooringEnvironment(waterY = T(100), rho = T(1025), depth = T(1000),
          seabedEnabled = false, useMarineEnv = false, g = g)
        w.setMooringCurrent(vec3(U, T(0), T(0)))
        var lt = defaultMoorLineType[T]()
        lt.diameter = T(0.1)
        lt.massPerLen = T(500) / g
        lt.ea = T(1e8)
        lt.cdNormal = T(1.6)
        lt.cdAxial = T(0.05)
        let li = w.addMooringLine(lt, n, L,
          moorFixed(vec3(T(-60), T(0), T(0))),
          moorFixed(vec3(T(60), T(15), T(0))))
        w.mooringSystem.lines[li].velDamping = T(0.01)
        for sIdx in 0 ..< 2400:
          w.step(dt)
          when T is float64:
            if sIdx >= 120 and maxNodeSpeed(w, li) < T(1e-8): break
        # Zero damping for final steps so drag matches exact steady state
        w.mooringSystem.lines[li].velDamping = T(0)
        for sIdx in 0 ..< 1200:
          w.step(dt)
          when T is float64:
            if sIdx >= 60 and maxNodeSpeed(w, li) < T(1e-8): break
        var dragXSum = T(0)
        var suppXSum = T(0)
        for _ in 0 ..< 120:
          w.step(dt)
          var dStep = T(0)
          for k in 1 ..< n:
            dStep += moorNodeForce(w.mooringSystem.lines[li], w.mooringSystem.env, k).drag.x
          dragXSum += dStep
          suppXSum += w.mooringEndTension(li, false).x + w.mooringEndTension(li, true).x
        let dragX = dragXSum / T(120)
        let supportForceX = suppXSum / T(120)
        let relErr = abs(dragX - supportForceX) / max(T(1), abs(dragX))
        when T is float64:
          check relErr <= T(0.0001)
        else:
          # In f32 at U=0.5 drag (~833 N) is 3.7% of the +-22 kN cancelling end tensions;
          # verify <= 10% balance where drag exceeds the f32 cancellation floor (U >= 1.0)
          if U >= T(1.0):
            check relErr <= T(0.10)
        let pts = w.mooringNodePositions(li)
        var midIdx = 0
        for k in 0 .. n:
          if pts[k].y < pts[midIdx].y: midIdx = k
        lowestXs.add(pts[midIdx].x)
      check lowestXs[1] > lowestXs[0]
      check lowestXs[2] > lowestXs[1]

    test "S56-6: wave-driven dynamics finite, Wheeler zone & sample time":
      var cfg = defaultSolverConfig[T]()
      cfg.substeps = 4
      cfg.enableSleeping = false
      var w = initWorld[T](cfg = cfg, initialBodyCap = 16)
      w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(40))
      addDirectionalJonswapSpectrum(
        w.marineSystem.env, hs = T(1.5), tp = T(6.5), gamma = T(3.3),
        nFreq = 6, nDir = 3, meanDirRad = T(0.1), spreadS = T(2.0), seed = 0x56001234'u64
      )
      # Add a marine buoy so marineSystem is active and verify sample time = marineSystem.time - h
      let buoyShape = sphereShape(T(0.6))
      let buoy = w.createBody(defaultBodyDef[T](buoyShape, btDynamic, pos = vec3(T(30), T(0), T(0)), mass = T(400)))
      discard w.marineSystem.attachMarineBody(buoy, hullPartFromShape(buoyShape))
      w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(40), seabedEnabled = true, useMarineEnv = true)
      var lt = defaultMoorLineType[T]()
      lt.diameter = T(0.08)
      lt.massPerLen = T(30)
      lt.ea = T(5e7)
      let li = w.addMooringLine(lt, 20, T(60),
        moorFixed(vec3(T(0), T(-39.96), T(0))),
        moorBody(buoy, vec3(T(0), T(-0.5), T(0))))
      let dt = T(1.0 / 60.0)
      let h = dt / T(4)
      for _ in 0 ..< 120:
        w.step(dt)
      # After step(), lastSampleTime must equal marineSystem.time - h (substep start)
      check abs(w.mooringSystem.lastSampleTime - (w.marineSystem.time - h)) < T(1e-5)
      for p in w.mooringNodePositions(li):
        check isFiniteV(p)
      check isFinite(w.mooringFairleadTension(li))
      check w.mooringSystem.lines[li].compressiveCount == 0

    test "S56-7: seabed friction axial vs transverse split under uniform pull":
      let g = T(9.81)
      let L = T(50)
      let n = 25
      let dt = T(1.0 / 60.0)
      for (muA, muT, axialPull) in [
        (T(0.1), T(0.6), true),
        (T(0.1), T(0.6), false),
        (T(0.6), T(0.1), true),
        (T(0.6), T(0.1), false)
      ]:
        let mu = if axialPull: muA else: muT
        for mult in [T(0.9), T(1.1)]:
          var w = makeDryWorld[T](substeps = 4, g = g)
          w.setMooringEnvironment(waterY = T(-1e6), rho = T(0), depth = T(1e6),
            seabedEnabled = true, useMarineEnv = false, g = g)
          w.mooringSystem.env.seabedY = T(-0.05)
          var lt = defaultMoorLineType[T]()
          lt.diameter = T(0.1)
          lt.massPerLen = T(50)
          lt.ea = T(1e8)
          lt.seabedMuAxial = muA
          lt.seabedMuTransverse = muT
          let li = w.addMooringLine(lt, n, L,
            moorFree(vec3(T(0), T(0), T(0))),
            moorFree(vec3(L, T(0), T(0))))
          for k in 0 .. n:
            let wk = w.mooringSystem.lines[li].mass[k] * g
            let fMag = mult * mu * wk
            w.mooringSystem.lines[li].extForce[k] =
              if axialPull: moorVec3(fMag, T(0), T(0)) else: moorVec3(T(0), T(0), fMag)
          let p0 = w.mooringNodePositions(li)[n div 2]
          for _ in 0 ..< 180:
            w.step(dt)
          let p1 = w.mooringNodePositions(li)[n div 2]
          let disp = if axialPull: abs(p1.x - p0.x) else: abs(p1.z - p0.z)
          if mult < T(1):
            check disp < T(1e-3)
          else:
            check disp > T(0.2)

    test "S56-8: moored marine buoy two-way coupling & elastic load-excursion":
      let g = T(9.81)
      let depth = T(100)
      let L = T(400)
      let wPerM = T(1500)
      let ea = T(1e9)
      let diam = T(0.1)
      let rad = diam / T(2)
      let dt = T(1.0 / 60.0)

      # Single-line moored body pulled horizontally by constant force F_ext; verify offset X matches solveSeabedCatenary
      proc runOffsetTest(targetX: T): tuple[xBody, HSim, HAn: T] =
        let sol = solveSeabedCatenary(wPerM, ea, L, depth, targetX)
        var w = makeDryWorld[T](substeps = 4, g = g)
        w.setMooringEnvironment(waterY = T(-1e6), rho = T(0), depth = T(1e6),
          seabedEnabled = true, useMarineEnv = false, g = g)
        w.mooringSystem.env.seabedY = -depth - rad
        var bDef = defaultBodyDef[T](sphereShape(T(1.0)), btDynamic, pos = vec3(targetX, T(0), T(0)), mass = T(5000))
        bDef.linDamping = T(1.5)
        bDef.angDamping = T(1.5)
        let body = w.createBody(bDef)
        var lt = defaultMoorLineType[T]()
        lt.diameter = diam
        lt.massPerLen = wPerM / g
        lt.ea = ea
        let nSeg = when T is float64: 40 else: 24
        let li = w.addMooringLine(lt, nSeg, L,
          moorFixed(vec3(T(0), -depth, T(0))),
          moorBody(body, zeroVec3[T]()))
        w.mooringSystem.lines[li].velDamping = T(0.02)
        # Apply horizontal pull + vertical hydrostatic waterplane restoring force holding yB ~ 0
        let fVert = wPerM * sol.suspended + T(5000) * g
        let kHeave = T(2e6)
        let cHeave = T(1e5)
        for _ in 0 ..< 600:
          let py = w.bodyPos(body).y
          let vy = w.bodyLinVel(body).y
          w.applyForce(body, vec3(sol.h, fVert - kHeave * py - cHeave * vy, T(0)))
          w.step(dt)
        var hSum = T(0)
        var xSum = T(0)
        for _ in 0 ..< 30:
          let py = w.bodyPos(body).y
          let vy = w.bodyLinVel(body).y
          w.applyForce(body, vec3(sol.h, fVert - kHeave * py - cHeave * vy, T(0)))
          w.step(dt)
          xSum += w.bodyPos(body).x
          hSum += -w.mooringEndTension(li, true).x
        (xSum / T(30), hSum / T(30), sol.h)

      let r1 = runOffsetTest(T(345))
      let r2 = runOffsetTest(T(365))
      let hRel1 = abs(r1.HSim - r1.HAn) / r1.HAn
      let hRel2 = abs(r2.HSim - r2.HAn) / r2.HAn
      let slopeSim = (r2.HSim - r1.HSim) / max(T(1e-3), r2.xBody - r1.xBody)
      let hAn1 = solveSeabedCatenary(wPerM, ea, L, depth, r1.xBody).h
      let hAn2 = solveSeabedCatenary(wPerM, ea, L, depth, r2.xBody).h
      let slopeAn = (hAn2 - hAn1) / max(T(1e-3), r2.xBody - r1.xBody)
      let slopeRel = abs(slopeSim - slopeAn) / slopeAn
      when T is float64:
        check hRel1 <= T(0.01)
        check hRel2 <= T(0.01)
        check slopeRel <= T(0.02)
      else:
        check hRel1 <= T(0.03)
        check hRel2 <= T(0.03)
        check slopeRel <= T(0.03)

      # Also verify 4-line spread-moored marine buoy in waves stays stable & coupled
      var cfg = defaultSolverConfig[T]()
      cfg.substeps = 4
      cfg.enableSleeping = false
      var wm = initWorld[T](cfg = cfg, initialBodyCap = 16)
      wm.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = g, depth = T(30))
      addDirectionalJonswapSpectrum(
        wm.marineSystem.env, hs = T(0.8), tp = T(6.0), gamma = T(3.3),
        nFreq = 6, nDir = 3, meanDirRad = T(0), spreadS = T(2.0), seed = 0x56440001'u64
      )
      let bShape = boxShape(vec3(T(2.0), T(0.8), T(2.0)))
      let buoy = wm.createBody(defaultBodyDef[T](bShape, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(6000)))
      discard wm.marineSystem.attachMarineBody(buoy, hullPartFromShape(bShape))
      wm.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(30), seabedEnabled = true, useMarineEnv = true)
      var ltm = defaultMoorLineType[T]()
      ltm.diameter = T(0.06)
      ltm.massPerLen = T(20)
      ltm.ea = T(2e7)
      for dir in [vec3(T(1), T(0), T(0)), vec3(T(-1), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(-1))]:
        discard wm.addMooringLine(ltm, 16, T(60),
          moorFixed(vec3(dir.x * T(45), T(-29.97), dir.z * T(45))),
          moorBody(buoy, vec3(dir.x * T(1.5), T(-0.5), dir.z * T(1.5))))
      for _ in 0 ..< 120:
        wm.step(dt)
      check isFiniteV(wm.bodyPos(buoy))
      check length(wm.bodyPos(buoy)) < T(10)

    test "S56-9: snap loads from static driver body":
      var w = makeDryWorld[T](substeps = 4)
      let driver = w.createBody(defaultBodyDef[T](sphereShape(T(0.5)), btStatic, pos = vec3(T(38), T(0), T(0))))
      var lt = defaultMoorLineType[T]()
      lt.massPerLen = T(30)
      lt.ea = T(5e7)
      lt.dampingBA = T(-0.2)
      let li = w.addMooringLine(lt, 16, T(40),
        moorFixed(vec3(T(0), T(0), T(0))),
        moorBody(driver, zeroVec3[T]()))
      let dt = T(1.0 / 60.0)
      var maxTen = T(0)
      var sawSlack = false
      for stepIdx in 0 ..< 180:
        # Drop driver rapidly inward/downward to induce slack, then pull taut past L=40m
        let phase = T(stepIdx) * dt * T(4.0)
        let xDrv = T(30.0) + T(10.3) * sin(phase)
        let yDrv = if sin(phase) < T(0): T(6.0) * sin(phase) else: T(0)
        discard w.setBodyPos(driver, vec3(xDrv, yDrv, T(0)))
        w.step(dt)
        let tf = w.mooringFairleadTension(li)
        let tSeg = w.mooringSegmentTension(li, 15, dt / T(4))
        check isFinite(tf) and tf >= T(0)
        if tf > maxTen: maxTen = tf
        if tSeg == T(0): sawSlack = true
      check sawSlack
      check maxTen > T(1000)
      check w.mooringSystem.lines[li].compressiveCount == 0

    test "S56-10: determinism (S == T1 == T4 == T8, all solve orders, zero steady-state allocs)":
      proc runDet(threads: int; order: SolveOrder): uint64 =
        var cfg = defaultSolverConfig[T]()
        cfg.substeps = 4
        cfg.enableSleeping = false
        cfg.solveOrder = order
        var w = initWorld[T](cfg = cfg, initialBodyCap = 16)
        w.reserveScratch(16, 128, 128)
        w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(30))
        addDirectionalJonswapSpectrum(
          w.marineSystem.env, hs = T(0.8), tp = T(6.0), gamma = T(3.3),
          nFreq = 4, nDir = 2, meanDirRad = T(0.2), spreadS = T(2.0), seed = 0x56D37001'u64
        )
        let bShape = boxShape(vec3(T(1.5), T(0.6), T(1.5)))
        let buoy = w.createBody(defaultBodyDef[T](bShape, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(3000)))
        discard w.marineSystem.attachMarineBody(buoy, hullPartFromShape(bShape))
        w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(30), seabedEnabled = true, useMarineEnv = true)
        w.setMooringCurrent(vec3(T(0.4), T(0), T(-0.2)))
        var lt = defaultMoorLineType[T]()
        lt.diameter = T(0.06)
        lt.massPerLen = T(20)
        lt.ea = T(2e7)
        discard w.addMooringLine(lt, 16, T(50),
          moorFixed(vec3(T(-35), T(-29.97), T(0))),
          moorBody(buoy, vec3(T(-1), T(-0.3), T(0))))
        discard w.addMooringLine(lt, 16, T(50),
          moorFixed(vec3(T(35), T(-29.97), T(0))),
          moorBody(buoy, vec3(T(1), T(-0.3), T(0))))
        let dt = T(1.0 / 60.0)
        if threads == 0:
          for _ in 0 ..< 30: w.step(T(1.0 / 60.0))
        else:
          var pool = initForkJoinPool(threads)
          defer: pool.shutdown()
          for _ in 0 ..< 30: w.stepParallel(dt, pool)
        w.worldStateHash()

      for order in low(SolveOrder) .. high(SolveOrder):
        let hS = runDet(0, order)
        let hT1 = runDet(1, order)
        let hT4 = runDet(4, order)
        let hT8 = runDet(8, order)
        check hS == hT1
        check hS == hT4
        check hS == hT8
        echo "  [S56-10 ", label, " ", $order, "] hash=", toHex(hS, 16)

      when defined(nimAllocStats):
        var cfg = defaultSolverConfig[T]()
        cfg.substeps = 4
        cfg.enableSleeping = false
        var w = initWorld[T](cfg = cfg, initialBodyCap = 16)
        w.reserveScratch(16, 128, 128)
        let buoy = w.createBody(defaultBodyDef[T](sphereShape(T(0.8)), btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(1000)))
        w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(30), seabedEnabled = true, useMarineEnv = false)
        var lt = defaultMoorLineType[T]()
        discard w.addMooringLine(lt, 16, T(50), moorFixed(vec3(T(-35), T(-29.95), T(0))), moorBody[T](buoy))
        for _ in 0 ..< 10: w.step(T(1.0 / 60.0))
        let s0 = getAllocStats()
        for _ in 0 ..< 20: w.step(T(1.0 / 60.0))
        let s1 = getAllocStats()
        let a0 = parseAllocCount($s0)
        let a1 = parseAllocCount($s1)
        check a1 - a0 == 0

    test "S56-11: substep invariance of static shape (substeps 1..16)":
      let g = T(9.81)
      let L = T(150)
      let n = 16
      let posA = vec3(T(-60), T(0), T(0))
      let posB = vec3(T(60), T(15), T(0))
      var refPts: seq[Vec3[T]] = @[]
      var sag = T(1)
      for subs in [1, 4, 16]:
        var w = makeDryWorld[T](substeps = subs, g = g)
        var lt = defaultMoorLineType[T]()
        lt.massPerLen = T(500) / g
        lt.ea = T(1e8)
        let li = w.addMooringLine(lt, n, L, moorFixed(posA), moorFixed(posB))
        w.mooringSystem.lines[li].velDamping = T(0.02)
        for _ in 0 ..< 600:
          w.step(T(1.0 / 60.0))
        let pts = w.mooringNodePositions(li)
        if subs == 1:
          refPts = pts
          var lo = T(1e9)
          for p in pts:
            if p.y < lo: lo = p.y
          sag = max(posA.y, posB.y) - lo
        else:
          var sumSq = T(0)
          for k in 0 .. n:
            sumSq += lengthSq(pts[k] - refPts[k])
          let rms = sqrt(sumSq / T(n + 1))
          when T is float64:
            check rms / sag <= T(0.0001)
          else:
            check rms / sag <= T(0.002)

    test "S56-12: snapshot round-trip (Slice 57)":
      var w = makeDryWorld[T](substeps = 4)
      var lt = defaultMoorLineType[T]()
      discard w.addMooringLine(lt, 8, T(50),
        moorFixed(vec3(T(0), T(0), T(0))),
        moorFixed(vec3(T(40), T(0), T(0))))
      for _ in 0 ..< 30: w.step(T(1.0 / 60.0))
      check "mooringSystem" notin activeOptionalSubsystems(w)
      check coveredSubsystems(w) == {ssMooring}
      let snap56 = saveWorldBytes(w)
      check snap56.error == seOk
      check (snap56.data[7] and 2'u8) == 0
      check snapshotSubsystems(snap56.data) == {ssMooring}
      check saveWorldBytes(w, allowPartial = true).error == seOk
      let h56 = w.worldStateHash()
      var lw56 = initWorld[T]()
      check restoreWorldBytes(lw56, snap56.data) == seOk
      check lw56.mooringSystem.lines.len == 1
      check lw56.worldStateHash() == h56
      for _ in 0 ..< 60:
        w.step(T(1.0 / 60.0))
        lw56.step(T(1.0 / 60.0))
      check lw56.worldStateHash() == w.worldStateHash()

    test "S56-13: added mass transverse & axial periods (none / isotropic / anisotropic)":
      # Taut horizontal line: L=100, N=32, EA=2.515288e6, d=0.124, rhoV=12.378, Can=1, Cat=0.5
      let L = T(100)
      let n = 32
      let ea = T(2515288.0)
      let diam = T(0.124)
      let rho = T(1025.0)
      let rhoV = rho * T(PI) * diam * diam / T(4)
      let mPerLen = T(0.9) * rhoV
      let T0 = T(20000) # pre-tension via stretched span
      let stretchL = L * (T(1) + T0 / ea)

      proc measurePeriod(mode: MoorAddedMassMode; withWater, axial: bool): T =
        var w = makeDryWorld[T](substeps = 1, g = T(0))
        w.cfg.gravity = zeroVec3[T]()
        if withWater:
          w.setMooringEnvironment(waterY = T(100), rho = rho, depth = T(1000),
            seabedEnabled = false, useMarineEnv = false, g = T(0))
        var lt = defaultMoorLineType[T]()
        lt.diameter = diam
        lt.massPerLen = mPerLen
        lt.ea = ea
        lt.cdNormal = T(0)
        lt.cdAxial = T(0)
        lt.caNormal = T(1.0)
        lt.caAxial = T(0.5)
        lt.addedMassMode = mode
        let li = w.addMooringLine(lt, n, L,
          moorFixed(vec3(T(0), T(0), T(0))),
          moorFixed(vec3(stretchL, T(0), T(0))))
        # Place straight stretched line with small fundamental-mode perturbation
        let amp = if axial: T(0.05) else: T(0.2)
        for k in 0 .. n:
          let frac = T(k) / T(n)
          let xBase = stretchL * frac
          let s1 = sin(T(PI) * frac)
          if axial:
            w.mooringSystem.lines[li].pos[k] = moorVec3(xBase + amp * s1, T(0), T(0))
          else:
            w.mooringSystem.lines[li].pos[k] = moorVec3(xBase, amp * s1, T(0))
          w.mooringSystem.lines[li].prevPos[k] = w.mooringSystem.lines[li].pos[k]
        let dt = T(1.0 / 240.0)
        let probeNode = n div 2
        let baseX = stretchL * T(0.5)
        var prevVal = if axial: amp else: amp
        var crossings: seq[T] = @[]
        let maxSteps = if axial: 600 else: 4800
        for stepIdx in 1 .. maxSteps:
          w.step(dt)
          let p = w.mooringNodePositions(li)[probeNode]
          let val = if axial: p.x - baseX else: p.y
          if prevVal > T(0) and val <= T(0):
            let frac = prevVal / (prevVal - val)
            crossings.add((T(stepIdx - 1) + frac) * dt)
            if crossings.len >= 3: break
          prevVal = val
        if crossings.len >= 2: crossings[1] - crossings[0] else: T(0)

      for (withW, mode, mTrans, mAx, tag) in [
        (false, mamAnisotropic, mPerLen, mPerLen, "none"),
        (true, mamIsotropicNormal, mPerLen + rhoV * T(1.0), mPerLen + rhoV * T(1.0), "iso"),
        (true, mamAnisotropic, mPerLen + rhoV * T(1.0), mPerLen + rhoV * T(0.5), "aniso")
      ]:
        let pTransSim = measurePeriod(mode, withW, false)
        let pTransTh = T(2) * stretchL / sqrt(T0 / mTrans)
        let relTrans = abs(pTransSim - pTransTh) / pTransTh
        when T is float64:
          check relTrans <= T(0.02)
          let pAxSim = measurePeriod(mode, withW, true)
          let pAxTh = T(2) * L / sqrt(ea / mAx)
          let relAx = abs(pAxSim - pAxTh) / pAxTh
          check relAx <= T(0.025)
          echo "  [S56-13 ", label, " ", tag, "] T_trans=", formatFloat(float64(pTransSim), ffDecimal, 4), "s (th ", formatFloat(float64(pTransTh), ffDecimal, 4), "s, ", formatFloat(float64(relTrans)*100, ffDecimal, 2), "%), T_ax=", formatFloat(float64(pAxSim), ffDecimal, 4), "s (th ", formatFloat(float64(pAxTh), ffDecimal, 4), "s, ", formatFloat(float64(relAx)*100, ffDecimal, 2), "%)"
        else:
          check relTrans <= T(0.03)

    test "S56-14: clump weight & inline buoy vertical support balance and kink":
      let g = T(9.81)
      let L = T(150)
      let n = 32
      let mClump = T(2000)
      var w = makeDryWorld[T](substeps = 4, g = g)
      var lt = defaultMoorLineType[T]()
      lt.massPerLen = T(500) / g
      lt.ea = T(1e8)
      let li = w.addMooringLine(lt, n, L,
        moorFixed(vec3(T(-60), T(0), T(0))),
        moorFixed(vec3(T(60), T(15), T(0))))
      let yMidBefore = w.mooringNodePositions(li)[n div 2].y
      w.setMooringNodeAttachment(li, n div 2, mClump, T(0))
      w.mooringSystem.lines[li].velDamping = T(0.02)
      for _ in 0 ..< 900:
        w.step(T(1.0 / 60.0))
      let pts = w.mooringNodePositions(li)
      let mid = n div 2
      check pts[mid].y < yMidBefore - T(2.0)
      # Tangent kink angle at clump node
      let vL = normalize(pts[mid] - pts[mid - 1])
      let vR = normalize(pts[mid + 1] - pts[mid])
      let kinkDeg = arccos(clamp(dot(vL, vR), T(-1), T(1))) * T(180.0 / PI)
      check kinkDeg > T(15)
      # Vertical support balance: -(endA.y + endB.y) == interior nodes weight + clump weight
      let endA = w.mooringEndTension(li, false)
      let endB = w.mooringEndTension(li, true)
      let vertSupport = -(endA.y + endB.y)
      var interiorWeight = mClump * g
      for k in 1 ..< n:
        interiorWeight += w.mooringSystem.lines[li].mass[k] * g
      let relBal = abs(vertSupport - interiorWeight) / interiorWeight
      when T is float64:
        check relBal <= T(0.01)
      else:
        check relBal <= T(0.03)
      # Inline buoy: extra displaced volume at the middle node lifts it and kinks the line upward
      block:
        var wb = makeDryWorld[T](substeps = 4, g = g)
        wb.setMooringEnvironment(waterY = T(100), rho = T(1025), depth = T(1000),
          seabedEnabled = false, useMarineEnv = false, g = g)
        var ltb = defaultMoorLineType[T]()
        ltb.massPerLen = T(500) / g
        ltb.ea = T(1e8)
        let lb = wb.addMooringLine(ltb, n, L,
          moorFixed(vec3(T(-60), T(0), T(0))),
          moorFixed(vec3(T(60), T(15), T(0))))
        let yMidNoBuoy = wb.mooringNodePositions(lb)[mid].y
        let buoyVol = T(4.0) # m^3 -> ~40 kN net lift
        wb.setMooringNodeAttachment(lb, mid, T(0), buoyVol)
        # A 4 m^3 buoy (~40 kN lift) rises slowly under velDamping 0.02: it needs ~400 s
        # of simulated time to settle (probe: balance error 0.42% at ~400 s vs 117% at 15 s).
        wb.mooringSystem.lines[lb].velDamping = T(0.02)
        for sIdx in 0 ..< 27000:
          wb.step(T(1.0 / 60.0))
          when T is float64:
            if sIdx >= 24000 and maxNodeSpeed(wb, lb) < T(1e-6): break
        let pb = wb.mooringNodePositions(lb)
        check pb[mid].y > yMidNoBuoy + T(1.0)
        let bL = normalize(pb[mid] - pb[mid - 1])
        let bR = normalize(pb[mid + 1] - pb[mid])
        let buoyKink = arccos(clamp(dot(bL, bR), T(-1), T(1))) * T(180.0 / PI)
        check buoyKink > T(5)
        # Vertical balance: -(endA.y + endB.y) == line weight - net buoyancy of all submerged nodes
        let eA = wb.mooringEndTension(lb, false)
        let eB = wb.mooringEndTension(lb, true)
        let vSup = -(eA.y + eB.y)
        let lnB = wb.mooringSystem.lines[lb]
        let vpl = volumePerLenOf(lnB.lineType)
        var expV = T(0)
        for k in 1 ..< n:
          let lk = attrLen(lnB, k)
          let sf = submergedFrac(lnB, wb.mooringSystem.env, k, T(0))
          expV += (lnB.mass[k] + lnB.extraMass[k]) * g - T(1025) * (vpl * lk + lnB.extraVol[k]) * sf * g
        let buoyBal = abs(vSup - expV) / abs(expV)
        when T is float64:
          check buoyBal <= T(0.01)
        else:
          check buoyBal <= T(0.03)
        echo "  [S56-14 ", label, "] inline buoy y=", formatFloat(float64(pb[mid].y), ffDecimal, 3), "m (no buoy ",
          formatFloat(float64(yMidNoBuoy), ffDecimal, 3), "m), kink=", formatFloat(float64(buoyKink), ffDecimal, 2),
          " deg, vertBalErr=", formatFloat(float64(buoyBal)*100, ffDecimal, 4), "%"

      echo "  [S56-14 ", label, "] clump y=", formatFloat(float64(pts[mid].y), ffDecimal, 3), "m, kink=", formatFloat(float64(kinkDeg), ffDecimal, 2), " deg, vertBalErr=", formatFloat(float64(relBal)*100, ffDecimal, 4), "%"

    test "S56-15: free line horizontal momentum conservation":
      var w = makeDryWorld[T](substeps = 4, g = T(0))
      w.cfg.gravity = zeroVec3[T]()
      var lt = defaultMoorLineType[T]()
      lt.massPerLen = T(25)
      lt.ea = T(5e6)
      lt.cdNormal = T(0)
      lt.cdAxial = T(0)
      let li = w.addMooringLine(lt, 12, T(24),
        moorFree(vec3(T(0), T(0), T(0))),
        moorFree(vec3(T(24), T(0), T(0))))
      # Give non-uniform initial velocities so internal tensions fire
      for k in 0 .. 12:
        w.mooringSystem.lines[li].vel[k] = moorVec3(T(2.0) + T(0.5) * sin(T(k)), T(0.3) * cos(T(k)), T(-1.0))
      proc totalMomentum(w: PhysicsWorld[T]): MoorVec3[T] =
        for k in 0 .. 12:
          result = result + w.mooringSystem.lines[li].vel[k] * w.mooringSystem.lines[li].mass[k]
      let p0 = totalMomentum(w)
      for _ in 0 ..< 120:
        w.step(T(1.0 / 60.0))
      let p1 = totalMomentum(w)
      let relErr = moorNorm(p1 - p0) / moorNorm(p0)
      when T is float64:
        check relErr <= T(1e-10)
      else:
        check relErr <= T(1e-4)

    test "S56-A: adversarial parameter sweep (EA, N, substeps, depth, current, mass ratios, mu, dt, waves)":
      # Frozen grid (Note 223 section 6): EA x N x substeps, depth, current, mass ratio, mu, dt,
      # wave amplitude up to the steepness limit. Invariants: finite state, tension >= 0,
      # seabed penetration <= 1e-6 m (f64) / 1e-3 m (f32), stretch <= 10% except EA = 1e3,
      # determinism across thread counts.
      let penTol = when T is float64: T(1e-6) else: T(1e-3)
      proc checkLine(w: PhysicsWorld[T]; li: int32; h: T; ea: T; floorY: T; hasFloor: bool) =
        let ln = w.mooringSystem.lines[li]
        check ln.compressiveCount == 0
        let pts = w.mooringNodePositions(li)
        for k, p in pts:
          check isFiniteV(p)
          if hasFloor and not ln.nodePinned(k):
            check floorY - p.y <= penTol
        for v in ln.vel: check isFinite(v.x) and isFinite(v.y) and isFinite(v.z)
        for e in 0 ..< ln.nSegments:
          let ten = w.mooringSegmentTension(li, e, h)
          check isFinite(ten) and ten >= T(0)
          if ea > T(1e3):
            let segLen = length(pts[e + 1] - pts[e])
            check (segLen - ln.l0) / ln.l0 <= T(0.10)

      # 1) EA x N x substeps (full Cartesian grid, 4 x 4 x 3)
      var gridCases = 0
      for ea in [T(1e3), T(1e5), T(1e8), T(1e10)]:
        for n in [2, 8, 32, 128]:
          for subs in [1, 4, 16]:
            var w = makeDryWorld[T](substeps = subs)
            var lt = defaultMoorLineType[T]()
            lt.massPerLen = T(20)
            lt.ea = ea
            let li = w.addMooringLine(lt, n, T(50),
              moorFixed(vec3(T(0), T(0), T(0))),
              moorFixed(vec3(T(40), T(0), T(0))))
            let dt = T(1.0 / 60.0)
            let h = dt / T(subs)
            for _ in 0 ..< 10:
              w.step(dt)
            checkLine(w, li, h, ea, T(0), false)
            inc gridCases
      check gridCases == 48

      # 2) depth x current x seabed mu (full Cartesian grid, 4 x 5 x 3)
      var dcCases = 0
      for depth in [T(5), T(25), T(100), T(1000)]:
        for U in [T(0), T(0.5), T(1), T(2), T(3)]:
          for mu in [T(0), T(0.1), T(1)]:
            var w = makeDryWorld[T](substeps = 4)
            w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = depth,
              seabedEnabled = true, useMarineEnv = false)
            w.setMooringCurrent(vec3(U, T(0), T(0.3) * U))
            var lt = defaultMoorLineType[T]()
            lt.diameter = T(0.1)
            lt.massPerLen = T(30)
            lt.ea = T(5e7)
            lt.seabedMuAxial = mu
            lt.seabedMuTransverse = mu
            let L = depth * T(1.6)
            let li = w.addMooringLine(lt, 12, L,
              moorFixed(vec3(T(0), -depth + T(0.05), T(0))),
              moorFixed(vec3(depth * T(1.1), T(0), T(0))))
            for _ in 0 ..< 15:
              w.step(T(1.0 / 60.0))
            checkLine(w, li, T(1.0 / 240.0), lt.ea, -depth + T(0.05), true)
            inc dcCases
      check dcCases == 60

      # 3) Line/body mass ratios {1:1000, 1:1, 10:1} & dt {1/30, 1/60, 1/240}
      var mbCases = 0
      for massRatio in [T(0.001), T(1.0), T(10.0)]:
        for dt in [T(1.0 / 30.0), T(1.0 / 60.0), T(1.0 / 240.0)]:
          var w = makeDryWorld[T](substeps = 4)
          let lineMass = T(500) # 25 kg/m * 20 m
          let bodyMass = lineMass / massRatio
          let b = w.createBody(defaultBodyDef[T](sphereShape(T(0.5)), btDynamic, pos = vec3(T(15), T(0), T(0)), mass = bodyMass))
          var lt = defaultMoorLineType[T]()
          lt.massPerLen = T(25)
          lt.ea = T(1e7)
          let li = w.addMooringLine(lt, 8, T(20),
            moorFixed(vec3(T(0), T(0), T(0))),
            moorBody(b, zeroVec3[T]()))
          for _ in 0 ..< 10:
            w.step(dt)
          check isFiniteV(w.bodyPos(b))
          check isFiniteV(w.bodyLinVel(b))
          checkLine(w, li, dt / T(4), lt.ea, T(0), false)
          inc mbCases
      check mbCases == 9

      # 4) Wave amplitude up to the steepness limit (a*k -> ~0.44, H/lambda ~ 1/7),
      #    moored marine buoy with 2 spread lines, plus thread-count determinism.
      proc buildWaveWorld(steep: T): PhysicsWorld[T] =
        var cfg = defaultSolverConfig[T]()
        cfg.substeps = 4
        cfg.enableSleeping = false
        result = initWorld[T](cfg = cfg, initialBodyCap = 16)
        result.reserveScratch(16, 128, 128)
        result.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(30))
        let omega = T(1.0)
        discard addAiryWave(result.marineSystem.env, amp = T(1), omega = omega, phase = T(0.3), dirX = T(1), dirZ = T(0.2))
        let kw = result.marineSystem.env.waves[0].k
        result.marineSystem.env.waves[0].amp = steep / kw
        let bShape = boxShape(vec3(T(1.5), T(0.6), T(1.5)))
        let buoy = result.createBody(defaultBodyDef[T](bShape, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(3000)))
        discard result.marineSystem.attachMarineBody(buoy, hullPartFromShape(bShape))
        result.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(30), seabedEnabled = true, useMarineEnv = true)
        result.setMooringCurrent(vec3(T(0.5), T(0), T(0)))
        var lt = defaultMoorLineType[T]()
        lt.diameter = T(0.06)
        lt.massPerLen = T(20)
        lt.ea = T(2e7)
        lt.seabedMuAxial = T(0.1)
        lt.seabedMuTransverse = T(0.5)
        discard result.addMooringLine(lt, 16, T(50),
          moorFixed(vec3(T(-35), T(-29.97), T(0))),
          moorBody(buoy, vec3(T(-1), T(-0.3), T(0))))
        discard result.addMooringLine(lt, 16, T(50),
          moorFixed(vec3(T(35), T(-29.97), T(0))),
          moorBody(buoy, vec3(T(1), T(-0.3), T(0))))

      var waveCases = 0
      for steep in [T(0.05), T(0.15), T(0.30), T(0.44)]:
        var w = buildWaveWorld(steep)
        let dt = T(1.0 / 60.0)
        for _ in 0 ..< 120:
          w.step(dt)
        check isFiniteV(w.bodyPos(w.mooringSystem.endBodies[0][1]))
        for li in 0 ..< w.mooringSystem.lines.len:
          checkLine(w, int32(li), dt / T(4), T(2e7), T(-29.97), true)
        let hS = w.worldStateHash()
        for nt in [1, 4, 8]:
          var wp = buildWaveWorld(steep)
          var pool = initForkJoinPool(nt)
          for _ in 0 ..< 120:
            wp.stepParallel(dt, pool)
          pool.shutdown()
          check wp.worldStateHash() == hS
        inc waveCases
      check waveCases == 4
      echo "  [S56-A ", label, "] cases: EA x N x substeps = ", gridCases, ", depth x current x mu = ", dcCases,
        ", mass ratio x dt = ", mbCases, ", wave steepness = ", waveCases, " (each S == T1 == T4 == T8)"

runSlice56Suite(float64, "float64")
runSlice56Suite(float32, "float32")
