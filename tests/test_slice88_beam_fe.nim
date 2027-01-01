## Slice 88: 3D beam finite elements and generalized eigenmodes.
import std/[unittest, math, strformat]
import ./slice88_common

proc root88(k: int): float64 =
  ## Solve cos(b) cosh(b) + 1 = 0, equivalently cos(b) + sech(b) = 0.
  let lo0 = [1.0, 4.0, 7.0]
  var lo = lo0[k]
  var hi = lo + 1.5
  for _ in 0 ..< 100:
    let mid = 0.5*(lo+hi)
    let f = cos(mid) + 1.0/cosh(mid)
    let fl = cos(lo) + 1.0/cosh(lo)
    if (f >= 0.0) == (fl >= 0.0): lo = mid else: hi = mid
  0.5*(lo+hi)

proc fieldEigen(fe: BeamMatrices[float64]; field: BeamField; count: int): tuple[freq: seq[float64], dofs: seq[int], eig: EigenResult[float64]] =
  for i in 0 ..< fe.n:
    if beamFieldOf(i mod 6) == field: result.dofs.add(i)
  let n = result.dofs.len
  var k = newSeq[float64](n*n)
  var m = newSeq[float64](n*n)
  for a in 0 ..< n:
    for b in 0 ..< n:
      k[a*n+b] = fe.k[result.dofs[a]*fe.n+result.dofs[b]]
      m[a*n+b] = fe.m[result.dofs[a]*fe.n+result.dofs[b]]
  result.eig = solveSymEigen(float64, k, m, n, count)
  for x in result.eig.values: result.freq.add(sqrt(float64(x)))

proc classifyMode[T: SomeFloat](b: FlexBody[T]; m: int): int =
  var e: array[4,float64]
  for node in 1 .. b.def.elements:
    for c in 0 ..< 3:
      e[c] += abs(float64(b.phi[(node*6+c)*b.nm+m]))
    e[3] += abs(float64(b.phi[(node*6+3)*b.nm+m]))
  for c in 1 ..< 4:
    if e[c] > e[result]: result = c

proc beamTests[T: SomeFloat](label: string) =
  suite "Slice 88 beam FE " & label:
    var w = world88[T]()
    let host = w.body88(btStatic)
    var d = kaneDef88[T](host, 20, 24)
    d.Iy = T(3.0e-7)

    test "analytic cantilever frequencies and mass orthonormality":
      let b = initFlexBody(d)
      let fe = assembleBeam(float64, d.properties, 20, true)
      let n = fe.n
      check n == 120
      let l = float64(d.L)
      let mu = float64(d.rho)*float64(d.A)
      var ys, zs: seq[float64]
      for m in 0 ..< b.nm:
        let c = classifyMode(b, m)
        if c == 1: ys.add(sqrt(float64(b.lambda[m])))
        elif c == 2: zs.add(sqrt(float64(b.lambda[m])))
      doAssert ys.len >= 3 and zs.len >= 3
      let gate = when T is float64: 0.0005 else: 0.001
      var worst = 0.0
      const table = [1.875104, 4.694091, 7.854757]
      for k in 0 ..< 3:
        let beta = root88(k)
        check abs(beta-table[k]) < 1e-6
        let ay = beta*beta*sqrt(float64(d.E)*float64(d.Iz)/(mu*l*l*l*l))
        let az = beta*beta*sqrt(float64(d.E)*float64(d.Iy)/(mu*l*l*l*l))
        let ey = abs(ys[k]-ay)/ay
        let ez = abs(zs[k]-az)/az
        worst = max(worst, max(ey, ez))
        check ey <= gate
        check ez <= gate

      # Axial and torsional modes are above the first 24 modes for this slender
      # beam; solve the same assembled system restricted to those fields.
      let axial = fieldEigen(fe, bfAxial, 1).freq[0]
      let torsion = fieldEigen(fe, bfTorsion, 1).freq[0]
      let aAx = PI/(2.0*l)*sqrt(float64(d.E)/float64(d.rho))
      let aTor = PI/(2.0*l)*sqrt(float64(d.G)*float64(d.J)/(float64(d.rho)*(float64(d.Iy)+float64(d.Iz))))
      let eAx = abs(float64(T(axial))-aAx)/aAx
      let eTor = abs(float64(T(torsion))-aTor)/aTor
      check eAx <= 0.001
      check eTor <= 0.001

      let nm = b.nm
      var ortho = 0.0
      var mphi = newSeq[float64](n*nm)
      for i in 0 ..< n:
        for j in 0 ..< n:
          let mij = float64(T(fe.m[i*n+j]))
          if mij != 0.0:
            for m in 0 ..< nm:
              mphi[i*nm+m] += mij*float64(b.phi[(6+j)*nm+m])
      var rows = newSeq[float64](nm)
      for a in 0 ..< nm:
        for c in 0 ..< nm:
          var s = 0.0
          for i in 0 ..< n: s += float64(b.phi[(6+i)*nm+a])*mphi[i*nm+c]
          if a == c: s -= 1.0
          rows[a] += abs(s)
        ortho = max(ortho, rows[a])
      let ogate = when T is float64: 1e-10 else: 1e-4
      check ortho < ogate
      echo &"S88 FE {label}: worst bending error {worst:.3e}; axial {axial:.4f} ({eAx:.3e}); torsion {torsion:.4f} ({eTor:.3e}); orthonormality {ortho:.3e}"

    test "full coupled spectrum includes axial and torsion modes of a short beam":
      var short = d
      short.elements = 6
      short.modes = 24
      short.L = T(1)
      short.A = T(0.01)
      short.Iy = T(8e-6)
      short.Iz = T(1e-5)
      short.J = T(1.8e-5)
      let b = initFlexBody(short)
      var seen: array[4,bool]
      for m in 0 ..< b.nm: seen[classifyMode(b,m)] = true
      for c in 0 ..< 4: check seen[c]

    test "fourth-order mesh convergence for bending":
      let beta = root88(2)
      let l = float64(d.L)
      let exact = beta*beta*sqrt(float64(d.E)*float64(d.Iz)/(float64(d.rho)*float64(d.A)*l*l*l*l))
      var errs: seq[float64]
      for ne in [4, 8, 16]:
        let fe = assembleBeam(float64, d.properties, ne, true)
        let f = fieldEigen(fe, bfY, 3).freq[2]
        errs.add(abs(float64(T(f))-exact)/exact)
      let r1 = log2(errs[0]/errs[1])
      let r2 = log2(errs[1]/errs[2])
      echo &"S88 convergence {label}: errors {errs[0]:.3e}, {errs[1]:.3e}, {errs[2]:.3e}; rates {r1:.3f}, {r2:.3f}"
      check r1 > 3.5 and r1 < 4.5
      check r2 > 3.3 and r2 < 4.7

    test "element matrices, static deflection and rotation invariance":
      let fe = assembleBeam(T, d.properties, 4, false)
      check fe.n == 30
      var massX = 0.0
      for a in 0 .. 4:
        for c in 0 .. 4: massX += float64(fe.m[(6*a)*fe.n+6*c])
      check abs(massX-12.0) < 1e-4
      var sym = 0.0
      for i in 0 ..< fe.n:
        for j in 0 ..< fe.n:
          sym = max(sym, abs(float64(fe.k[i*fe.n+j]-fe.k[j*fe.n+i])))
          sym = max(sym, abs(float64(fe.g1[i*fe.n+j]-fe.g1[j*fe.n+i])))
      check sym < 1e-3

      # Rotate the beam to an oblique direction: frequencies are unchanged and
      # the transformed invariants reproduce the original total contraction.
      var r = d
      r.elements = 6
      r.modes = 8
      var o = r
      o.axisLocal = v88[T](1, 2, 2)
      o.axisYLocal = v88[T](2, -1, 0)
      o.rootLocal = v88[T](0.3, -0.2, 0.7)
      let b1 = initFlexBody(r)
      let b2 = initFlexBody(o)
      for m in 0 ..< 8:
        check abs(float64(b1.lambda[m]-b2.lambda[m])) <= (when T is float64: 1e-9 else: 2e-5)*float64(b1.lambda[m])
      for a in 0 ..< 8:
        for c in 0 ..< 8:
          var s1, s2 = 0.0
          for k in 0 ..< 3:
            s1 += float64(b1.S[k*3+k][a*8+c])
            s2 += float64(b2.S[k*3+k][a*8+c])
          let expect = if a == c: 1.0 else: 0.0
          if classifyMode(b1,a) != 3 and classifyMode(b1,c) != 3:
            check abs(s1-expect) < (when T is float64: 1e-9 else: 1e-4)
          check abs(s1-s2) < (when T is float64: 1e-8 else: 2e-4)
      let mp = flexBeamMassProperties(o)
      check abs(float64(mp.mass)-12.0) < 1e-4
      let mid = o.rootLocal + normalize(o.axisLocal)*T(5)
      check length(mp.center-mid) < 1e-5

    test "invalid definitions raise ValueError":
      var bad: seq[FlexBeamDef[T]]
      var x = d
      x.L = T(0); bad.add(x)
      x = d; x.L = T(-1); bad.add(x)
      x = d; x.E = T(0); bad.add(x)
      x = d; x.elements = 41; bad.add(x)
      x = d; x.modes = 25; bad.add(x)
      x = d; x.modes = 0; bad.add(x)
      x = d; x.zeta = T(-0.1); bad.add(x)
      x = d; x.axisLocal = zeroVec3[T](); bad.add(x)
      x = d; x.rho = T(NaN); bad.add(x)
      x = d; x.axisYLocal = x.axisLocal; bad.add(x)
      for q in bad:
        expect ValueError:
          discard w.addFlexBeam(q)
      check w.flexBeamCount() == 0
      expect ValueError:
        discard solveSymEigen(float64, @[1.0, 0.0, 0.0, 1.0], @[1.0, 0.0, 0.0, -1.0], 2)

beamTests[float64]("f64")
beamTests[float32]("f32")
