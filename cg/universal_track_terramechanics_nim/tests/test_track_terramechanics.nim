import std/[unittest, math]
import track_terramechanics_lib

func soils[T: SomeFloat](): array[3, SoilParams[T]] =
  [
    SoilParams[T](kc: T(990), kPhi: T(1_528_000), n: T(1.1), c: T(1040), phi: T(28 * PI / 180), kShear: T(0.025)),
    SoilParams[T](kc: T(5270), kPhi: T(1_515_000), n: T(0.7), c: T(1720), phi: T(29 * PI / 180), kShear: T(0.025)),
    SoilParams[T](kc: T(1400), kPhi: T(820_000), n: T(1), c: T(170), phi: T(35 * PI / 180), kShear: T(0.025))
  ]

proc runAll[T: SomeFloat](label: string) =
  let tol = when T is float32: 2e-5 else: 1e-10
  let L = T(2.67)
  let b = T(0.38)
  let W = T(54000)
  suite "Track terramechanics " & label:
    test "initialization and invalid dimensions":
      let r = initShoeRing(L, b, L / T(20))
      check r.n == 20
      check r.jx.len == 20 and r.jy.len == 20
      check abs(float(r.shoeXFromFront(0) - T(0.5) * r.pitch)) < tol
      check r.phase == T(0)
      expect ValueError:
        discard initShoeRing(T(0), b, T(0.1))
      expect ValueError:
        discard initShoeRing(L, b, T(NaN))
      let single = initShoeRing(T(1), T(1), T(5))
      check single.n == 1

    test "steady traction matches Janosi-Hanamoto in both directions":
      var worst = 0.0
      for soil in soils[T]():
        let law = shoeLawFromSoil(soil)
        for count in [20, 40]:
          for s0 in [0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.9]:
            for direction in [1.0, -1.0]:
              if direction < 0 and (s0 != 0.05 and s0 != 0.4): continue
              let s = T(s0)
              var r = initShoeRing(L, b, L / T(count))
              let vb = T(5 * direction)
              let h = T(1.0 / 240)
              # Track-surface displacement relative to ground opposes the chassis motion.
              let u = -vb * s
              let p = W / (L * b)
              var acc = 0.0
              var cnt = 0
              for step in 0 ..< 240 * 3:
                for k in 0 ..< r.n:
                  r.accumulateSlip(k, u, T(0), h)
                r.advanceBelt(vb, h, u, T(0))
                if step >= 240:
                  var fx = T(0)
                  for k in 0 ..< r.n:
                    fx += shoeStress(law, p, r.jx[k], r.jy[k]).tx * b * r.pitch
                  acc += float(fx)
                  inc cnt
              let fnum = acc / float(cnt)
              let fcl = float(janosiHanamotoTraction(law.c, law.phi, law.kShear, W, L * b, s, L)) * direction
              let rel = abs(fnum - fcl) / abs(fcl)
              if direction > 0:
                worst = max(worst, rel)
                check rel <= 5e-4
              else:
                check rel <= 5e-4

    test "sub-step entry correction forward and reverse":
      var r = initShoeRing(T(2), T(0.5), T(0.5))
      check r.n == 4
      r.jx = @[T(1), T(2), T(3), T(4)]
      r.jy = @[T(10), T(20), T(30), T(40)]
      r.advanceBelt(T(2), T(0.15), T(-1), T(0.5))
      # travel 0.3 -> phase 0.3, offset -0.2
      check abs(r.phase - T(0.3)) < T(1e-5)
      check r.transitions == 1
      check r.exitX == T(4) and r.exitY == T(40)
      check r.jx[1] == T(1) and r.jx[2] == T(2) and r.jx[3] == T(3)
      check abs(r.shoeXFromFront(0) - T(0.05)) < T(1e-5)
      check abs(r.jx[0] - T(-0.05 / 2)) < T(1e-5)
      check abs(r.jy[0] - T(0.5 * 0.05 / 2)) < T(1e-5)

      r.phase = T(0)
      r.jx = @[T(1), T(2), T(3), T(4)]
      r.advanceBelt(T(-2), T(0.4), T(1), T(-0.5))
      # travel -0.8 -> offset -0.8 -> wraps to -0.3 -> 0.2: two wraps
      check abs(r.phase - T(0.2)) < T(1e-5)
      check r.transitions == 2
      check r.exitX == T(2)
      check r.jx[0] == T(3) and r.jx[1] == T(4)
      let d3 = T(2) - r.shoeXFromFront(3)
      let d2 = T(2) - r.shoeXFromFront(2)
      check abs(r.jx[3] - d3 / T(2)) < T(1e-5)
      check abs(r.jx[2] - d2 / T(2)) < T(1e-5)

      let before = r.jx
      r.advanceBelt(T(0), T(1), T(3), T(3))
      check r.jx == before
      check r.transitions == 0

      # Every shoe displacement equals slip rate times time on the patch, both directions.
      for direction in [1.0, -1.0]:
        for speed in [0.2, 5.0, 300.0]:
          var ring = initShoeRing(T(2), T(0.5), T(0.2))
          let vb = T(direction * speed)
          let u = -T(0.1) * vb
          for step in 0 ..< 2400:
            for k in 0 ..< ring.n: ring.accumulateSlip(k, u, T(0), T(1.0/240))
            ring.advanceBelt(vb, T(1.0/240), u, T(0))
          for k in 0 ..< ring.n:
            let x = ring.shoeXFromFront(k)
            check x >= T(-1e-5) and x <= T(2.00001)
            let d = if direction > 0: x else: T(2) - x
            check abs(ring.jx[k] + T(0.1 * direction) * d) < T(0.002)
          check ring.phase >= T(0) and ring.phase < ring.pitch

      var one = initShoeRing(T(1), T(1), T(1))
      one.advanceBelt(T(3), T(1), T(-1), T(0))
      check one.phase >= T(0) and one.phase < one.pitch
      one.advanceBelt(T(-3), T(1), T(1), T(0))
      check one.phase >= T(0) and one.phase < one.pitch

    test "stress direction, limits and firm ground":
      let law = firmShoeLaw(T(0.8))
      check law.c == T(0)
      check abs(tan(law.phi) - T(0.8)) < T(1e-5)
      check shoeStress(law, T(10000), T(0), T(0)) == (T(0), T(0))
      check shoeStress(law, T(0), T(0.1), T(0)) == (T(0), T(0))
      let t = shoeStress(law, T(10000), T(0.03), T(-0.04))
      check t.tx < T(0) and t.ty > T(0)
      check abs(t.tx / t.ty - T(0.03 / -0.04)) < T(1e-5)
      let sat = shoeStress(law, T(10000), T(10), T(0))
      check abs(sat.tx + T(8000)) < T(0.01)
      let soil = soils[T]()[1]
      let sl = shoeLawFromSoil(soil)
      check sl.c == soil.c and sl.phi == soil.phi and sl.kShear == soil.kShear

    test "shear energy derivative equals stress":
      let law = shoeLawFromSoil(soils[T]()[1])
      check shoeShearEnergy(law, T(50000), T(0)) == T(0)
      check shoeShearEnergy(law, T(0), T(0.1)) == T(0)
      let eps = when T is float32: T(0.001) else: T(1e-7)
      for j0 in [0.0001, 0.00024, 0.00025, 0.001, 0.01, 0.025, 0.1, 0.5]:
        let j = T(j0)
        let d = (shoeShearEnergy(law, T(50000), j + eps) - shoeShearEnergy(law, T(50000), j - eps)) / (T(2) * eps)
        let tau = -shoeStress(law, T(50000), j, T(0)).tx
        when T is float32:
          check abs(d - tau) / T(50000) < T(0.01)
        else:
          check abs(d - tau) / max(T(1), abs(tau)) <= T(1e-6)
        check shoeShearEnergy(law, T(50000), -j) == shoeShearEnergy(law, T(50000), j)

    test "trapezoidal pressure normalisation and clamping":
      let m = 20000
      let dx = L / T(m)
      for moment0 in [0.0, 10000.0, -10000.0, 50000.0, -50000.0, 500000.0]:
        let mom = T(moment0)
        var sumF = 0.0
        var sumM = 0.0
        var minP = Inf
        for i in 0 ..< m:
          let x = -T(0.5) * L + (T(i) + T(0.5)) * dx
          let p = trapezoidPressure(W, mom, L, b, x)
          minP = min(minP, float(p))
          sumF += float(p) * float(b) * float(dx)
          sumM += float(p) * float(b) * float(dx) * float(x)
        check minP >= 0
        check abs(sumF - float(W)) / float(W) < 2e-4
        if abs(moment0) <= 10000:
          check abs(sumM - moment0) / (float(W) * float(L)) < 2e-4
      check trapezoidPressure(T(0), T(10), L, b, T(0)) == T(0)
      check abs(trapezoidPressure(W, T(0), L, b, T(0.3)) - W / (L * b)) < T(0.05)
      check trapezoidPressure(W, T(50000), L, b, -T(0.5) * L) == T(0)

    test "closed-form slip limits":
      let s = soils[T]()[1]
      check janosiHanamotoTraction(s.c, s.phi, s.kShear, W, L*b, T(0), L) == T(0)
      let tiny = T(0.000001)
      let f = janosiHanamotoTraction(s.c, s.phi, s.kShear, W, L*b, tiny, L)
      let linear = (L*b*s.c + W*tan(s.phi)) * tiny * L / s.kShear / T(2)
      check abs(f - linear) / linear < T(0.001)
      let a = janosiHanamotoTraction(s.c, s.phi, s.kShear, W, L*b, T(0.2), L)
      let c = janosiHanamotoTraction(s.c, s.phi, s.kShear, W, L*b, T(-0.2), L)
      check a == -c
      for boundary in [0.9999, 1.0, 1.0001]:
        let slip = T(0.01 * boundary) * s.kShear / L
        let ff = janosiHanamotoTraction(s.c, s.phi, s.kShear, W, L*b, slip, L)
        let x = float(slip) * float(L) / float(s.kShear)
        let refF = float(L*b*s.c + W*tan(s.phi)) * (1 - (1 - exp(-x)) / x)
        check abs(float(ff) - refF) / refF < 1e-3

    test "Bekker sinkage and compaction round trip":
      # Reference values from the equivalent wheel formulation at 54 kN, radius 0.3 m, width 0.38 m.
      let ss = soils[T]()
      let refs = [
        (0.35330466217712847, 31155.962888452195, 487334.8927402171),
        (0.2132054025212562, 24697.99706080765, 518237.52201375295),
        (0.4814782840793352, 36280.039403257026, 396586.06030745246)
      ]
      let relTol = when T is float32: 2e-4 else: 1e-10
      for i in 0 ..< 3:
        let (zRef, rcRef, pRef) = refs[i]
        let soil = ss[i]
        let z = bekkerTrackSinkage(soil, T(pRef), b)
        check abs(float(z) - zRef) / zRef < relTol
        let pBack = (soil.kc / b + soil.kPhi) * pow(z, soil.n)
        check abs(float(pBack) - pRef) / pRef < relTol
        let rc = bekkerTrackCompaction(soil, T(pRef), b)
        check abs(float(rc) - rcRef) / rcRef < relTol
        check bekkerTrackSinkage(soil, T(0), b) == T(0)
        check bekkerTrackCompaction(soil, T(1000), T(0)) == T(0)
      check bekkerTrackSinkage(SoilParams[T](), T(1000), b) == T(0)

    test "high-pass filter and stability guard":
      var f = initHighPass[T]()
      check f.tauF == T(0.5)
      for i in 0 ..< 2400:
        f.updateHighPass(T(0.4), T(-0.2), T(1.0 / 240), f.tauF)
      check abs(f.ufx - T(0.4)) < T(1e-4)
      check abs(f.ufy + T(0.2)) < T(1e-4)
      check highPassGuardZeta(T(0.5), T(60), T(1.0 / 240)) == T(0.5)
      check abs(highPassGuardZeta(T(0.5), T(600), T(1.0 / 120)) - T(0.1)) < T(1e-6)
      check highPassGuardZeta(T(0.5), T(0), T(1.0 / 120)) == T(0.5)

runAll[float64]("f64")
runAll[float32]("f32")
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
