## Build Slice 87 S87-0: fixed-cell transport and yaw-damping kernels.
import std/[unittest, math]
import nim_physics
proc fixedCellTests[T: SomeFloat](label: string) =
  let tol = when T is float32: 2e-6 else: 1e-12
  let ctol = when T is float32: 1e-5 else: 1e-11
  let lim = when T is float32: 0.99999 else: 0.999999999
  let K = T(0.025)
  let law = firmShoeLaw(T(0.8), K)
  suite "Fixed-cell transport and yaw damping " & label:
    test "stationary belt and nonpositive time leave the ring unchanged":
      var r = initShoeRing(T(2), T(0.5), T(0.4))
      var sc = initFixedCellScratch(r)
      var p = newSeq[T](r.n)
      for k in 0 ..< r.n:
        p[k] = T(10000)
        r.jx[k] = T(0.01) * T(k + 1)
        r.jy[k] = -T(0.002)
        check abs(float64(sc.x[k] - (T(1) - (T(k) + T(0.5)) * r.pitch))) < tol
        check sc.wheel[k] == -1
      r.exitX = T(0.123)
      r.exitY = T(-0.321)
      let before = r
      check r.advanceFixedCells(T(0), T(0.01), law, p, sc) == 0.0
      check r == before
      check r.advanceFixedCells(T(1), T(0), law, p, sc) == 0.0
      check r == before
      check r.advanceFixedCells(T(-1), T(-0.01), law, p, sc) == 0.0
      check r == before

    test "independent reference, mirrored transport and conservation":
      for n in [1, 2, 5, 20, 21, 80]:
        for cour in [0.3, 1.0, 1.7, float(n), float(n) + 0.5]:
          for profile in 0 .. 2:
            var fw = initShoeRing(T(2.67), T(0.38), T(2.67) / T(n))
            check fw.n == n
            var p = newSeq[T](n)
            for k in 0 ..< n:
              p[k] = T(20000 + 100 * k)
              var z = 0.0
              if profile == 0: z = 0.02 + 0.8 * float(k) / float(n)
              elif profile == 1: z = 0.8 * sin(float(k) * 1.7 + 0.3)
              else: z = (if k mod 2 == 0: 0.999 else: -0.4)
              let j = normalizedToBristle(T(z), T(-0.3 * z), K)
              fw.jx[k] = j.x
              fw.jy[k] = j.y
            var bw = fw
            for k in 0 ..< n:
              bw.jx[k] = fw.jx[n - 1 - k]
              bw.jy[k] = fw.jy[n - 1 - k]
            var pb = newSeq[T](n)
            for k in 0 ..< n: pb[k] = p[n - 1 - k]
            var sf = initFixedCellScratch(fw)
            var sb = initFixedCellScratch(bw)
            var inputX = newSeq[float](n)
            var inputY = newSeq[float](n)
            for k in 0 ..< n:
              let m = sqrt(float(fw.jx[k])^2 + float(fw.jy[k])^2)
              let f = if m > 0: (1.0 - exp(-m / float(K))) / m else: 0.0
              inputX[k] = float(fw.jx[k]) * f
              inputY[k] = float(fw.jy[k]) * f
            let h = T(1)
            let vb = T(cour) * fw.pitch
            # Classify the input Courant number in the precision under test.
            let ct = abs(vb) * h / fw.pitch
            let C = float(ct)
            let whole = min(n, int(floor(ct)))
            let frac = if ct >= T(n): 0.0 else: float(ct - T(whole))

            # Independent scalar reference on a component.
            proc reference(inp: seq[float]): tuple[outp: seq[float], flow: float, face: float] =
              var sh = newSeq[float](inp.len)
              let count = inp.len
              for q in 0 ..< count:
                if q < whole:
                  result.flow += inp[count - 1 - q]
                else:
                  sh[q] = inp[q - whole]
              result.outp = sh
              if frac > 0.0 and ct < T(count):
                var faces = newSeq[float](count)
                for i in 0 ..< count:
                  let a = if i == 0: 0.0 else: sh[i - 1]
                  let b = sh[i]
                  let c = if i + 1 == count: b else: sh[i + 1]
                  let dl = b - a
                  let dr = c - b
                  var s = 0.0
                  if dl * dr > 0:
                    s = (if dl > 0: 1.0 else: -1.0) * min(0.5 * abs(c - a), min(2 * abs(dl), 2 * abs(dr)))
                  faces[i] = b + 0.5 * (1.0 - frac) * s
                for q in 0 ..< count:
                  let inflow = if q == 0: 0.0 else: faces[q - 1]
                  result.outp[q] = sh[q] + frac * (inflow - faces[q])
                result.flow += frac * faces[count - 1]
                result.face = faces[count - 1]
              else:
                result.face = if whole > 0: inp[count - whole] else: 0.0

            let rx = reference(inputX)
            let ry = reference(inputY)
            var u0, u1 = 0.0
            let area = float(fw.width * fw.pitch)
            for k in 0 ..< n:
              u0 += area * 0.5 * float(tauLimit(law, p[k])) * float(K) * (inputX[k]^2 + inputY[k]^2)
            let e1 = fw.advanceFixedCells(vb, h, law, p, sf)
            let e2 = bw.advanceFixedCells(-vb, h, law, pb, sb)
            var sumIn, sumOut, sumInY, sumOutY: float
            var lo = 0.0
            var hi = 0.0
            for k in 0 ..< n:
              lo = min(lo, inputX[k])
              hi = max(hi, inputX[k])
            for k in 0 ..< n:
              let a = bristleToNormalized(fw.jx[k], fw.jy[k], K)
              let b = bristleToNormalized(bw.jx[n-1-k], bw.jy[n-1-k], K)
              check abs(float(a.x) - rx.outp[k]) <= tol
              check abs(float(a.y) - ry.outp[k]) <= tol
              let mtol = when T is float32: 1e-6 else: 1e-12
              check abs(float(a.x - b.x)) <= mtol
              check abs(float(a.y - b.y)) <= mtol
              check sqrt(float(a.x)^2 + float(a.y)^2) <= lim + ctol
              if profile == 0:
                check float(a.x) >= lo - ctol and float(a.x) <= hi + ctol
              sumIn += inputX[k]
              sumInY += inputY[k]
              sumOut += float(a.x)
              sumOutY += float(a.y)
              u1 += area * 0.5 * float(tauLimit(law, p[k])) * float(K) * (float(a.x)^2 + float(a.y)^2)
            check abs(sumIn - (sumOut + rx.flow)) <= ctol
            check abs(sumInY - (sumOutY + ry.flow)) <= ctol
            check abs(e1 - (u0 - u1)) <= (when T is float32: 1e-5 else: 1e-10) * max(1.0, abs(u0))
            check abs(e1 - e2) <= (when T is float32: 1e-5 else: 1e-10) * max(1.0, abs(u0))
            let ex = bristleToNormalized(fw.exitX, fw.exitY, K)
            check abs(float(ex.x) - rx.face) <= tol
            check abs(float(ex.y) - ry.face) <= tol
            check fw.phase == T(0) and fw.transitions == 0
            check bw.phase == T(0) and bw.transitions == 0
            if C >= float(n):
              for k in 0 ..< n:
                check fw.jx[k] == T(0) and fw.jy[k] == T(0)

    test "modal coefficient and filter convergence":
      check abs(float(modalYawDamping(T(0.5), T(100), T(400), T(100))) - 50.0) <= tol * 50
      check modalYawDamping(T(0), T(100), T(400), T(100)) == T(0)
      check modalYawDamping(T(0.5), T(-1), T(400), T(100)) == T(0)
      check modalYawDamping(T(0.5), T(100), T(0), T(100)) == T(0)
      check modalYawDamping(T(0.5), T(100), T(400), T(-1)) == T(0)
      var value = T(0)
      var hp = initHighPass[T](T(0.5))
      for i in 0 ..< 2400:
        value.updateYawFilter(T(0.3), T(1.0/240), T(0.5))
        hp.updateHighPass(T(0.3), T(0), T(1.0/240), T(0.5))
      check value == hp.ufx
      check abs(float(value) - 0.3) < 1e-5
      value.updateYawFilter(T(-0.7), T(0.1), T(0))
      check value == T(-0.7)
      check mcSlope(T(0), T(1), T(3)) == T(1.5)
      check mcSlope(T(0), T(-1), T(-3)) == T(-1.5)
      check mcSlope(T(0), T(1), T(0)) == T(0)
      let z = bristleToNormalized(T(0.003), T(-0.004), K)
      let j = normalizedToBristle(z.x, z.y, K)
      check abs(float(j.x) - 0.003) < (when T is float32: 1e-8 else: 1e-14)
      check abs(float(j.y) + 0.004) < (when T is float32: 1e-8 else: 1e-14)

    test "compensated energy sum":
      var sum = T(0)
      var correction = 0.0
      sum.addCompensatedTrackEnergy(correction, 1.0)
      let tiny = 1e-8
      var naive = sum
      for i in 0 ..< 10000:
        sum.addCompensatedTrackEnergy(correction, tiny)
        naive += T(tiny)
      let recovered = float64(sum) - correction
      check abs(recovered - (1.0 + 10000.0 * tiny)) < 1e-10
      when T is float32:
        check abs(float64(naive) - (1.0 + 10000.0 * tiny)) > 1e-5

    test "pivoted three by three solve":
      # First pivot is zero; the second row has the largest first-column entry.
      var a = [[T(0), T(2), T(1), T(5)],
               [T(4), T(-1), T(0), T(2)],
               [T(-4), T(1), T(3), T(1)]]
      # Solution x = 1, y = 2, z = 1.
      let x = solveYawSystem(a)
      check abs(float(x[0]) - 1.0) <= tol * 2
      check abs(float(x[1]) - 2.0) <= tol * 2
      check abs(float(x[2]) - 1.0) <= tol * 2
      check abs(float(a[0][0]) - 1.0) <= tol
      var inactive = [[T(1), T(0), T(0), T(0)],
                      [T(0), T(2), T(0), T(6)],
                      [T(0), T(0), T(1), T(0)]]
      let y = solveYawSystem(inactive)
      check y == [T(0), T(3), T(0)]

fixedCellTests[float64]("f64")
fixedCellTests[float32]("f32")

import ./slice87_common

proc api87[T: SomeFloat](label: string) =
  let g = geom87("G11")
  let h = T(1) / T(240)
  suite "S87-0 registration and setter " & label:
    test "registration defaults and explicit damping":
      var r = rig87[T](g)
      check r.w.trackedSoilResponse(r.vi) == tsrContinuousYaw
      check r.veh87.yawControl.yawDamperZeta == T(0.5)
      check r.veh87.yawControl.yawDampingConfigured
      check not r.veh87.yawControl.hasAdvanced
      for s in 0 .. 1:
        check r.veh87.yawControl.scratch[s].x.len == 20

      var direct = r.veh87
      direct.yawControl = TrackedYawControl[T](yawDamperZeta: T(0.8), hasAdvanced: true)
      direct.yawControl.filters[0].lateral = T(0.3)
      direct.yawControl.ledgerCorrection[2] = 1e-9
      let a = r.w.addTrackedVehicle(direct)
      check r.w.trackedSystem.vehicles[a].yawControl.yawDamperZeta == T(0.8)
      check r.w.trackedSystem.vehicles[a].yawControl.yawDampingConfigured
      check not r.w.trackedSystem.vehicles[a].yawControl.hasAdvanced
      check r.w.trackedSystem.vehicles[a].yawControl.filters[0].lateral == T(0)
      check r.w.trackedSystem.vehicles[a].yawControl.ledgerCorrection[2] == 0

      direct.yawControl = TrackedYawControl[T](yawDampingConfigured: true, yawDamperZeta: T(0))
      let b = r.w.addTrackedVehicle(direct)
      check r.w.trackedSystem.vehicles[b].yawControl.yawDamperZeta == T(0)
      check r.w.trackedSystem.vehicles[b].yawControl.yawDampingConfigured
      r.w.setTrackedSoilResponse(b, tsrContinuousYaw, T(0))
      check r.w.trackedSystem.vehicles[b].yawControl.yawDamperZeta == T(0)

      direct.yawControl = TrackedYawControl[T](soilResponseCode: 1, yawDamperZeta: T(0.9))
      direct.yawControl.filters[1].lateral = T(1)
      let c = r.w.addTrackedVehicle(direct)
      check r.w.trackedSoilResponse(c) == tsrLegacyDiscrete
      check r.w.trackedSystem.vehicles[c].yawControl.yawDamperZeta == T(0.5)
      check r.w.trackedSystem.vehicles[c].yawControl.yawDampingConfigured
      check r.w.trackedSystem.vehicles[c].yawControl.filters[1].lateral == T(0)
      for s in 0 .. 1:
        check r.w.trackedSystem.vehicles[c].yawControl.scratch[s].x.len == 20
      check r.veh87.yawControl.groundBodies.len == 12

    test "invalid setter and registration inputs leave the world unchanged":
      var r = rig87[T](g)
      var before = r.w.worldStateHash()
      for idx in [-1'i32, 1'i32]:
        expect ValueError:
          r.w.setTrackedSoilResponse(idx, tsrContinuousYaw)
        expect ValueError:
          discard r.w.trackedSoilResponse(idx)
        check r.w.worldStateHash() == before
      for code in [2, 255]:
        var mode: TrackSoilResponse
        when sizeof(TrackSoilResponse) == 1:
          mode = cast[TrackSoilResponse](uint8(code))
        elif sizeof(TrackSoilResponse) == 2:
          mode = cast[TrackSoilResponse](uint16(code))
        elif sizeof(TrackSoilResponse) == 4:
          mode = cast[TrackSoilResponse](uint32(code))
        else:
          mode = cast[TrackSoilResponse](int64(code))
        expect ValueError:
          r.w.setTrackedSoilResponse(r.vi, mode)
        check r.w.worldStateHash() == before
        var bad = r.veh87
        bad.yawControl.soilResponseCode = uint8(code)
        expect ValueError:
          discard r.w.addTrackedVehicle(bad)
        check r.w.worldStateHash() == before
      for z in [NaN, Inf, -Inf, -0.1]:
        expect ValueError:
          r.w.setTrackedSoilResponse(r.vi, tsrContinuousYaw, T(z))
        check r.w.worldStateHash() == before
        expect ValueError:
          r.w.setTrackedSoilResponse(r.vi, tsrLegacyDiscrete, T(z))
        check r.w.worldStateHash() == before
        var bad = r.veh87
        bad.yawControl.yawDamperZeta = T(z)
        expect ValueError:
          discard r.w.addTrackedVehicle(bad)
        check r.w.worldStateHash() == before

    test "mode switching and filters before and after the first step":
      var r = rig87[T](g)
      r.w.trackedSystem.vehicles[0].yawControl.filters[0].lateral = T(0.2)
      r.w.step(T(0))
      check not r.veh87.yawControl.hasAdvanced
      r.w.setTrackedSoilResponse(r.vi, tsrLegacyDiscrete)
      check r.w.trackedSoilResponse(r.vi) == tsrLegacyDiscrete
      check r.veh87.yawControl.yawDamperZeta == T(0.5)
      check r.veh87.yawControl.filters[0].lateral == T(0)
      r.w.setTrackedSoilResponse(r.vi, tsrContinuousYaw)
      check r.w.trackedSoilResponse(r.vi) == tsrContinuousYaw
      r.w.step(h)
      check r.veh87.yawControl.hasAdvanced
      let before = r.w.worldStateHash()
      expect ValueError:
        r.w.setTrackedSoilResponse(r.vi, tsrLegacyDiscrete)
      check r.w.worldStateHash() == before

      r.w.drive87(r.vi, -0.1, 0.1)
      for i in 0 ..< 480: r.w.step(h)
      let filters = r.veh87.yawControl.filters
      check filters[0].lateral != T(0) or filters[1].lateral != T(0) or filters[0].longitudinal != T(0)
      r.w.setTrackedSoilResponse(r.vi, tsrContinuousYaw, T(0.7))
      check r.veh87.yawControl.yawDamperZeta == T(0.7)
      check r.veh87.yawControl.filters == filters
      check abs(float(r.w.trackedState(r.vi).tracks[0].yawDamperTorque -
                      r.veh87.states[0].yawDamperTorque)) == 0
      r.w.setTrackedSoilResponse(r.vi, tsrContinuousYaw, T(0))
      for s in 0 .. 1:
        check r.veh87.yawControl.filters[s].lateral == T(0)
        check r.veh87.yawControl.filters[s].longitudinal == T(0)
      for i in 0 ..< 20: r.w.step(h)
      for s in 0 .. 1:
        check r.veh87.yawControl.filters[s].lateral == T(0)
        check r.veh87.states[s].yawDamperTorque == T(0)

      # A vehicle added to an already-running world can be configured before its first step.
      let late = r.w.addCrawlerAt87(g, vec3(T(20), crawlerRideHeight[T](), T(0)))
      check not r.w.trackedSystem.vehicles[late].yawControl.hasAdvanced
      r.w.setTrackedSoilResponse(late, tsrLegacyDiscrete)
      check r.w.trackedSoilResponse(late) == tsrLegacyDiscrete
      r.w.setTrackedSoilResponse(late, tsrContinuousYaw, T(0.4))
      r.w.setTrackedSoilResponse(late, tsrLegacyDiscrete)
      r.w.step(h)
      check r.w.trackedSystem.vehicles[late].yawControl.hasAdvanced
      expect ValueError:
        r.w.setTrackedSoilResponse(late, tsrContinuousYaw)

    test "sleeping first step and waking on configuration change":
      for legacy in [false, true]:
        var r = rig87[T](g, legacy = legacy, sleep = true)
        # Force the chassis asleep before its first tracked substep.
        let di = int(r.w.arena.denseIndex(r.veh87.chassis))
        r.w.arena.states[di].flags = r.w.arena.states[di].flags or BodyFlagSleeping
        r.w.stepTrackedSubstep(h)
        check r.veh87.yawControl.hasAdvanced
        expect ValueError:
          r.w.setTrackedSoilResponse(r.vi, if legacy: tsrContinuousYaw else: tsrLegacyDiscrete)

      var r = rig87[T](g, sleep = true)
      r.w.drive87(r.vi, 0, 0, 1)
      for i in 0 ..< 240 * 5: r.w.step(h)
      let di = int(r.w.arena.denseIndex(r.veh87.chassis))
      check r.w.arena.isSleeping(di)
      let before = r.w.worldStateHash()
      r.w.setTrackedSoilResponse(r.vi, tsrContinuousYaw, T(0.5))
      check r.w.arena.isSleeping(di)
      check r.w.worldStateHash() == before
      r.w.setTrackedSoilResponse(r.vi, tsrContinuousYaw, T(0.8))
      check not r.w.arena.isSleeping(di)

api87[float64]("f64")
api87[float32]("f32")
