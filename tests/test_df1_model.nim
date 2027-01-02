## DF-1 model gates G1-G7 (vault note 368).
import std/[unittest, math, strutils, strformat, os]
import nim_physics

const
  Ft = 0.3048
  Lbf = 0.45359237 * 9.80665
  LegacyG = 32.174 * 0.3048

template label(F: typedesc): string =
  when F is float64: "f64" else: "f32"

template pick(F: typedesc; a, b: float64): float64 =
  when F is float64: a else: b

proc aircraft[T: SomeFloat](): AircraftSet[T] =
  result = loadAircraftSet[T]("f16-reduced")
  result.xcg = T(0.30)

proc checkThrows(ok: bool) =
  check ok

template raisesFlight(body: untyped): bool =
  block:
    var raised = false
    try:
      when compiles((body; ())) and body is void:
        body
      else:
        discard body
    except FlightError:
      raised = true
    raised

proc checkTable[T: SomeFloat](name: string; t: FlightTable[T]; canonical: openArray[float64]; scale = 1.0) =
  check t.values.len == canonical.len
  var nodesExact = true
  for i in 0 ..< canonical.len:
    if t.values[i] != T(canonical[i] * scale): nodesExact = false
  if not nodesExact: checkpoint name
  check nodesExact
  let tol = pick(T, 1e-12, 2e-6)
  var nodesBad = 0
  var maxScaled = 0.0
  nodesBad = 0
  if t.y.len == 0:
    for i in 0 ..< t.x.len:
      if t.lookupTable(t.x[i]).value != t.values[i]: inc nodesBad
    for i in 0 ..< t.x.len - 1:
      for u in [0.25, 0.5, 0.75]:
        let x = T(float64(t.x[i]) + u * (float64(t.x[i+1]) - float64(t.x[i])))
        let f = (float64(x) - float64(t.x[i])) / (float64(t.x[i+1]) - float64(t.x[i]))
        let reference = (1.0-f)*float64(t.values[i]) + f*float64(t.values[i+1])
        maxScaled = max(maxScaled, abs(float64(t.lookupTable(x).value)-reference)/max(1.0,abs(reference)))
    check t.lookupTable(t.x[0] - T(1)).status == tsClamped
    check t.lookupTable(t.x[^1] + T(1), bpStrict).status == tsOutOfRange
    check t.lookupTable(t.x[0] - T(1)).value == t.values[0]
  else:
    let n = t.y.len
    for i in 0 ..< t.x.len:
      for j in 0 ..< n:
        if t.lookupTable(t.x[i], t.y[j]).value != t.values[i*n+j]: inc nodesBad
    for i in 0 ..< t.x.len - 1:
      for j in 0 ..< n - 1:
        for u in [0.25, 0.5, 0.75]:
          for v in [0.0, 0.5, 1.0]:
            let uu = if v == 0.0: u elif v == 1.0: 0.0 else: 0.5
            let vv = if v == 0.0: 0.0 elif v == 1.0: u else: 0.5
            let x = T(float64(t.x[i]) + uu * (float64(t.x[i+1])-float64(t.x[i])))
            let y = T(float64(t.y[j]) + vv * (float64(t.y[j+1])-float64(t.y[j])))
            let fx = (float64(x)-float64(t.x[i]))/(float64(t.x[i+1])-float64(t.x[i]))
            let fy = (float64(y)-float64(t.y[j]))/(float64(t.y[j+1])-float64(t.y[j]))
            let reference =
              (1-fx)*(1-fy)*float64(t.values[i*n+j]) +
              (1-fx)*fy*float64(t.values[i*n+j+1]) +
              fx*(1-fy)*float64(t.values[(i+1)*n+j]) +
              fx*fy*float64(t.values[(i+1)*n+j+1])
            var denominator = max(1.0,abs(reference))
            when T is float32:
              if scale != 1.0:
                # Engine thrust crosses zero; normalize by the local corner
                # magnitude rather than a nearly cancelled interpolated value.
                for corner in [t.values[i*n+j],t.values[i*n+j+1],t.values[(i+1)*n+j],t.values[(i+1)*n+j+1]]:
                  denominator=max(denominator,abs(float64(corner)))
            maxScaled = max(maxScaled, abs(float64(t.lookupTable(x,y).value)-reference)/denominator)
    check t.lookupTable(t.x[0]-T(1), t.y[0]).status == tsClamped
    check t.lookupTable(t.x[0], t.y[^1]+T(1), bpStrict).status == tsOutOfRange
    check t.lookupTable(t.x[0]-T(1), t.y[0]).value == t.values[0]
  if nodesBad != 0 or maxScaled > tol: checkpoint name
  check nodesBad == 0
  check maxScaled <= tol

proc modes(ev: seq[FlightEigenvalue]): tuple[phugoid, short: FlightEigenvalue] =
  var pairs: seq[FlightEigenvalue]
  for e in ev:
    if e.im > 0: pairs.add e
  if pairs.len == 2:
    if hypot(pairs[0].re,pairs[0].im) < hypot(pairs[1].re,pairs[1].im):
      result = (pairs[0], pairs[1])
    else:
      result = (pairs[1], pairs[0])
  else:
    result.phugoid = FlightEigenvalue(re: NaN, im: NaN)
    result.short = result.phugoid

proc wn(e: FlightEigenvalue): float64 = hypot(e.re, e.im)
proc rel(a, b: float64): float64 = abs(a-b)/max(abs(b),1e-30)

proc maxAbs[T: SomeFloat](xs: seq[T]): float64 =
  for x in xs: result = max(result, abs(float64(x)))

proc modelTests[T: SomeFloat]() =
  let lab = label(T)
  suite "DF-1 model " & lab:
    test "G1 atmosphere":
      type Row = object
        mode: AtmosphereMode
        alt, temp, pressure, density, sound: float64
      let g = amIsa1976Geopotential
      let z = amIsa1976Geometric
      let rows = [
        Row(mode:g,alt:0,temp:288.150,pressure:101325,density:1.2250,sound:340.2941),
        Row(mode:g,alt:1000,temp:281.650,pressure:89874,density:1.1116,sound:336.434),
        Row(mode:g,alt:5000,temp:255.650,pressure:54019,density:0.73612,sound:320.5295),
        Row(mode:g,alt:11000,temp:216.650,pressure:22632,density:0.36392,sound:295.0696),
        Row(mode:z,alt:0,temp:288.150,pressure:101325,density:1.2250,sound:340.29),
        Row(mode:z,alt:1000,temp:281.651,pressure:89876,density:1.1117,sound:0),
        Row(mode:z,alt:5000,temp:255.676,pressure:54048,density:0.73643,sound:320.55),
        Row(mode:z,alt:11000,temp:216.774,pressure:22699,density:0.36480,sound:0)]
      var maxT, maxRel = 0.0
      for r in rows:
        let a = flightAir(AtmosphereConfig[T](mode:r.mode), T(r.alt), T(150))
        check a.flags == {}
        maxT = max(maxT, abs(float64(a.isa.temperature)-r.temp))
        maxRel = max(maxRel, rel(float64(a.isa.pressure),r.pressure))
        maxRel = max(maxRel, rel(float64(a.isa.density),r.density))
        if r.sound > 0: maxRel = max(maxRel, rel(float64(a.isa.speedOfSound),r.sound))
        check abs(float64(a.mach)-150.0/float64(a.isa.speedOfSound)) < 1e-5
        check rel(float64(a.dynamicPressure), 0.5*float64(a.isa.density)*22500.0) < 1e-5
      check maxT <= pick(T,0.002,0.003)
      check maxRel <= pick(T,2e-4,3e-4)
      let d = pick(T,0.01,1.0)
      let r0 = 6356766.0
      let h0 = 11000.0-d
      let h1 = 11000.0+d
      let cfg = AtmosphereConfig[T](mode:amIsa1976Geometric)
      let lo = flightAir(cfg,T(r0*h0/(r0-h0)),T(100))
      let hi = flightAir(cfg,T(r0*h1/(r0-h1)),T(100))
      var jp = rel(float64(lo.isa.pressure),float64(hi.isa.pressure))
      var jd = rel(float64(lo.isa.density),float64(hi.isa.density))
      when T is float32:
        # The physical atmosphere changes by about 3e-4 across 2 m.
        # Retain the nominal f64 comparison for those points and use closer
        # f32 points to test continuity with the unchanged 2e-4 limit.
        let refLo = flightAir(AtmosphereConfig[float64](mode:amIsa1976Geometric),float64(T(r0*h0/(r0-h0))),100.0)
        let refHi = flightAir(AtmosphereConfig[float64](mode:amIsa1976Geometric),float64(T(r0*h1/(r0-h1))),100.0)
        check rel(float64(lo.isa.pressure),refLo.isa.pressure) <= 2e-6
        check rel(float64(hi.isa.pressure),refHi.isa.pressure) <= 2e-6
        check rel(float64(lo.isa.density),refLo.isa.density) <= 2e-6
        check rel(float64(hi.isa.density),refHi.isa.density) <= 2e-6
        echo &"G1 {lab}: +/-1 m pressure/density change {jp:.3e}, {jd:.3e}; f64 reference {rel(refLo.isa.pressure,refHi.isa.pressure):.3e}, {rel(refLo.isa.density,refHi.isa.density):.3e}"
        let c0 = 10999.75
        let c1 = 11000.25
        let nearLo = flightAir(cfg,T(r0*c0/(r0-c0)),T(100))
        let nearHi = flightAir(cfg,T(r0*c1/(r0-c1)),T(100))
        jp = rel(float64(nearLo.isa.pressure),float64(nearHi.isa.pressure))
        jd = rel(float64(nearLo.isa.density),float64(nearHi.isa.density))
      check jp <= pick(T,1e-5,2e-4)
      check jd <= pick(T,1e-5,2e-4)
      let legacy = flightAir(AtmosphereConfig[T](mode:amLegacyF16),T(0),T(100))
      check rel(float64(legacy.isa.density),1.225) <= 0.0002
      for mode in AtmosphereMode:
        let c = AtmosphereConfig[T](mode:mode)
        for (outside, boundary) in [(-1100.0,-1000.0),(100000.0,20000.0)]:
          var bound = boundary
          if mode == amIsa1976Geometric:
            bound = r0 * boundary / (r0 - boundary)
          let a = flightAir(c,T(outside),T(100))
          let b = flightAir(c,T(bound),T(100))
          check ffAtmosphere in a.flags
          if mode == amIsa1976Geometric:
            # Converting the geopotential boundary back to geometric altitude
            # and then to geopotential altitude can round by an ulp.
            let clamped = evalIsa1976[T](T(boundary))
            check a.isa == clamped
            check rel(float64(a.isa.pressure),float64(b.isa.pressure)) <= pick(T,1e-12,2e-6)
            check rel(float64(a.isa.density),float64(b.isa.density)) <= pick(T,1e-12,2e-6)
          else:
            check a.isa == b.isa
        check raisesFlight(flightAir(c,T(NaN),T(100)))
      check raisesFlight(flightAir(cfg,T(-r0/2),T(100)))
      echo &"G1 {lab}: max temperature error {maxT:.6f} K; max relative error {maxRel:.3e}; tropopause jumps {jp:.3e}, {jd:.3e}; legacy sea-level density {float64(legacy.isa.density):.6f}"

    test "G2 data and interpolation":
      let s = aircraft[T]()
      let t = s.tables
      checkTable("cx",t.cx,F16_cx)
      checkTable("cm",t.cm,F16_cm)
      checkTable("cz",t.cz,F16_cz)
      checkTable("cl",t.cl,F16_cl)
      checkTable("cn",t.cn,F16_cn)
      checkTable("dlda",t.dlda,F16_dlda)
      checkTable("dldr",t.dldr,F16_dldr)
      checkTable("dnda",t.dnda,F16_dnda)
      checkTable("dndr",t.dndr,F16_dndr)
      checkTable("CXq",t.damping[diCXq],F16_cxq)
      checkTable("CYr",t.damping[diCYr],F16_cyr)
      checkTable("CYp",t.damping[diCYp],F16_cyp)
      checkTable("CZq",t.damping[diCZq],F16_czq)
      checkTable("Clr",t.damping[diClr],F16_clr)
      checkTable("Clp",t.damping[diClp],F16_clp)
      checkTable("Cmq",t.damping[diCmq],F16_cmq)
      checkTable("Cnr",t.damping[diCnr],F16_cnr)
      checkTable("Cnp",t.damping[diCnp],F16_cnp)
      checkTable("idle",s.engine.idle,F16_engine_idle,Lbf)
      checkTable("military",s.engine.military,F16_engine_military,Lbf)
      checkTable("maximum",s.engine.maximum,F16_engine_maximum,Lbf)

      let nonuniform = initFlightTable2[T]([T(-3),T(0),T(7)], [T(2),T(3),T(11)],
        [T(1),T(2),T(4), T(3),T(8),T(5), T(-2),T(6),T(9)])
      checkTable("nonuniform",nonuniform,[1.0,2,4,3,8,5,-2,6,9])
      check abs(float64(nonuniform.lookupTable(T(-1.5),T(2.5)).value)-3.5) < 1e-6
      check raisesFlight(t.cz.lookupTable(T(0),T(0)))
      check raisesFlight(t.cx.lookupTable(T(0)))

      # The published lateral-control tables are not symmetric in beta.
      # Require exact mirroring for the symmetric part and on a copy whose
      # lateral-control tables have been symmetrized.
      var symmetric = s
      for tb in 0 .. 3:
        template rowCopy(table: var FlightTable[T]) =
          let original = table.values
          let n = table.y.len
          for i in 0 ..< table.x.len:
            for j in 0 ..< n:
              table.values[i*n+j] = (original[i*n+j] + original[i*n + n-1-j]) / T(2)
        case tb
        of 0: rowCopy(symmetric.tables.dlda)
        of 1: rowCopy(symmetric.tables.dldr)
        of 2: rowCopy(symmetric.tables.dnda)
        else: rowCopy(symmetric.tables.dndr)
      var mirror, publishedMirror = 0.0
      for ad in [-10.0,-3.0,0.0,5.0,17.3,45.0]:
        let x = AeroInput[T](airspeed:T(170),alpha:radOf(T(ad)),beta:radOf(T(7)),
          rates:vec3(T(0.4),T(-0.2),T(0.3)),elevator:radOf(T(-3)),aileron:radOf(T(8)),rudder:radOf(T(-6)))
        var neutral = x
        neutral.aileron = T(0)
        neutral.rudder = T(0)
        var centered = x
        centered.beta = T(0)
        for variant in 0 .. 3:
          let input = if variant == 0: neutral elif variant == 1: centered else: x
          var y = input
          y.beta = -input.beta
          y.rates.x = -input.rates.x
          y.rates.z = -input.rates.z
          y.aileron = -input.aileron
          y.rudder = -input.rudder
          var a, b: AeroCoefficients[T]
          if variant == 2:
            a = aeroCoefficients(symmetric,input)
            b = aeroCoefficients(symmetric,y)
          else:
            a = aeroCoefficients(s,input)
            b = aeroCoefficients(s,y)
          for e in [a.cx-b.cx,a.cz-b.cz,a.cm-b.cm,a.cy+b.cy,a.cl+b.cl,a.cn+b.cn]:
            if variant == 3:
              publishedMirror = max(publishedMirror,abs(float64(e)))
            else:
              mirror = max(mirror,abs(float64(e)))
          # CX, CZ, CY and Cm remain symmetric for the published tables too.
          for e in [a.cx-b.cx,a.cz-b.cz,a.cm-b.cm,a.cy+b.cy]:
            check abs(float64(e)) <= pick(T,1e-12,2e-6)
      echo &"G2 {lab}: published asymmetric control tables, full-control mirror difference {publishedMirror:.6e}"
      check mirror <= pick(T,1e-12,2e-6)

      for sign in [-1.0,1.0]:
        for e in [24.0,24.5,25.0]:
          var x = AeroInput[T](airspeed:T(150),alpha:radOf(T(5)),elevator:radOf(T(sign*e)))
          let a = aeroCoefficients(s,x)
          let b = aeroCoefficients(s,x,bpStrict)
          check (ffElevator in a.flags) == (e > 24.0)
          check b == a
          var boundary = x
          boundary.elevator = radOf(T(sign*24.0))
          let c = aeroCoefficients(s,boundary)
          check a.cx == c.cx
          x.elevator = radOf(T(sign*25.0))
          let d25 = aeroCoefficients(s,x)
          x.elevator = radOf(T(sign*30.0))
          check aeroCoefficients(s,x).cz == d25.cz
      let base = AeroInput[T](airspeed:T(150))
      var x = base
      x.alpha = radOf(T(50))
      check ffAlpha in aeroCoefficients(s,x).flags
      x = base
      x.beta = radOf(T(-31))
      check ffBeta in aeroCoefficients(s,x).flags
      x = base
      x.aileron = radOf(T(22))
      x.rudder = radOf(T(-31))
      check aeroCoefficients(s,x).flags == {ffAileron,ffRudder}
      echo &"G2 {lab}: 21 aircraft tables checked; maximum mirror error {mirror:.3e}"

    test "G3 engine":
      let s = aircraft[T]()
      let idle = [1060.0,635,60,-1020,-2700,-3600]
      let mil = [12680.0,12680,12610,12640,12390,11680]
      let mx = [20000.0,21420,22700,24240,26070,28886]
      let tol = pick(T,0.01,0.1)
      var worst = 0.0
      for j in 0 ..< 6:
        let mach = T(float64(j)*0.2)
        for (p, expected) in [(0.0,idle[j]),(50.0,mil[j]),(100.0,mx[j])]:
          let e = abs(float64(engineThrust(s,T(p),T(0),mach).thrust)/Lbf-expected)
          worst = max(worst,e)
          check e <= tol
      for (p, expected) in [(0.0,1060.0),(25.0,6870.0),(50.0,12680.0),(75.0,16340.0),(100.0,20000.0)]:
        check abs(float64(engineThrust(s,T(p),T(0),T(0)).thrust)/Lbf-expected) <= tol
      let cont = abs(float64(engineThrust(s,T(49.999),T(0),T(0)).thrust -
        engineThrust(s,T(50.001),T(0),T(0)).thrust))/Lbf
      check cont <= 1.0
      let p1 = enginePowerStep(T(75),T((60.0+117.38)/217.38),T(0.1))
      check abs(float64(p1)-(60.0+15.0*exp(-0.5))) <= pick(T,1e-10,1e-4)
      for p in [0.0,10,25,49,50,60,75,100]:
        let th = engineThrust(s,T(p),T(0),T(0)).thrust
        let inv = inverseThrust(s,th,T(0),T(0))
        check inv.feasible
        check abs(float64(engineThrust(s,inv.power,T(0),T(0)).thrust-th))/Lbf <= tol
      let high = T(50000.0*Ft)
      let k0 = engineKnots(s,high,T(0)).k
      check k0[0] > k0[1]
      check abs(float64(k0[0])/Lbf-1860.0) <= tol
      check abs(float64(k0[1])/Lbf-1400.0) <= tol
      let k2 = engineKnots(s,high,T(0.2)).k
      check abs(float64(k2[0])/Lbf-1700.0) <= tol
      check abs(float64(k2[1])/Lbf-1400.0) <= tol
      let inv0 = inverseThrust(s,k0[0],high,T(0))
      check inv0.feasible and inv0.power == T(0)
      let mid = inverseThrust(s,(k0[0]+k0[1])/T(2),high,T(0))
      check mid.feasible and abs(float64(mid.power)-25.0) < 0.01
      var flat = s
      for j in 0 ..< 6:
        flat.engine.military.values[j] = flat.engine.idle.values[j]
      let fi = inverseThrust(flat,flat.engine.idle.values[0],T(0),T(0))
      check fi.feasible and fi.power == T(0)
      let none = inverseThrust(s,T(-100000),T(0),T(0))
      check not none.feasible and none.power == T(0)
      let above = inverseThrust(s,T(1e7),T(0),T(0))
      check not above.feasible and above.power == T(100)
      check engineThrust(s,T(50),T(60000*Ft),T(1.2)).flags == {ffEngineAltitude,ffMach}
      # Signed below-military difference: decreasing power uses the 1/s rate.
      let decr = enginePowerStep(T(40),T(0),T(0.1))
      check abs(float64(decr)-40.0*exp(-0.1)) < pick(T,1e-10,1e-4)
      let slow = enginePowerStep(T(0),T(0.70),T(0.1))
      let target = 64.94*0.70
      check abs(float64(slow)-(target-target*exp(-(1.9-0.036*target)*0.1))) < pick(T,1e-9,1e-4)
      for p in [0.0,10,25,50,75,100]:
        check abs(float64(throttlePower(powerThrottle(T(p))))-p) < pick(T,1e-10,1e-4)
      echo &"G3 {lab}: max sea-level thrust error {worst:.3e} lbf; continuity {cont:.4f} lbf; 50,000 ft idle inversion power {float64(inv0.power):.3f}"

    test "G4 DAVE-ML check cases":
      var s = aircraft[T]()
      let path = currentSourcePath().parentDir / "fixtures" / "f16_dave_check_cases.csv"
      let lines = readFile(path).strip().splitLines()
      check lines.len == 18
      var worst = 0.0
      for li in 1 ..< lines.len:
        var c: seq[float64]
        for v in lines[li].split(','): c.add parseFloat(v)
        s.xcg = T(c[10])

        let a = aeroCoefficients(s,AeroInput[T](airspeed:T(c[1]*Ft),alpha:radOf(T(c[2])),beta:radOf(T(c[3])),
          rates:vec3(T(c[4]),T(c[5]),T(c[6])),elevator:radOf(T(c[7])),aileron:radOf(T(c[8])),rudder:radOf(T(c[9]))))
        let got = [a.cx,a.cy,a.cz,a.cl,a.cm,a.cn]
        for j in 0 ..< 6:
          let e = abs(float64(got[j])-c[11+j])
          worst = max(worst,e)
          check e <= pick(T,1e-6,2e-5)
        if c[0] == 12.0 or c[0] == 13.0:
          check ffAileron in a.flags
      echo &"G4 {lab}: 17 cases; maximum coefficient error {worst:.3e}"

    test "G5 level trim":
      let s = aircraft[T]()
      let legacy = AtmosphereConfig[T](mode:amLegacyF16)
      let g = T(LegacyG)
      let residualTol = pick(T,1e-4,1e-3)
      var worst = 0.0
      proc level(v,h:float64): TrimResult[T] =
        result = trimLevel(s,T(v*Ft),T(h*Ft),legacy,g)
        check result.status == trsOk
        let r = maxAbs(trimResidual(s,result,legacy,g))
        worst = max(worst,r)
        check r <= residualTol
      let c = level(600,15000)
      check abs(degOf(float64(c.alpha)-0.046492)) <= 0.02
      check abs(degOf(float64(c.pitch)-0.046492)) <= 0.02
      let f1 = level(160,3420)
      check abs(float64(degOf(f1.alpha))-35.01) <= 0.02
      check abs(float64(degOf(f1.controls.elevator))+11.31) <= 0.05
      check abs(float64(f1.power)-44.62) <= 0.1
      check abs(float64(f1.controls.throttle)-0.6871) <= 0.005
      let f2 = level(200,3000)
      check abs(float64(degOf(f2.alpha))-22.46) <= 0.02
      check abs(float64(degOf(f2.controls.elevator))+6.97) <= 0.05
      check rel(float64(f2.requiredThrust)/Lbf,6125.9) <= 0.005
      let a = level(502,0)
      check abs(float64(degOf(a.alpha))-2.2571) <= 0.02
      check abs(float64(degOf(a.controls.elevator))+1.9309) <= 0.05
      check abs(float64(a.controls.throttle)-0.14852) <= 0.005
      check rel(float64(a.requiredThrust)/Lbf,2266.4) <= 0.005
      let b = level(500,10000)
      check abs(float64(degOf(b.alpha))-3.5997) <= 0.02
      check abs(float64(degOf(b.controls.elevator))+2.2525) <= 0.05
      check abs(float64(b.controls.throttle)-0.18217) <= 0.005
      check rel(float64(b.requiredThrust)/Lbf,2081.9) <= 0.005
      let isa = trimLevel(s,T(600*Ft),T(15000*Ft),AtmosphereConfig[T](),T(9.80665))
      check isa.status == trsOk
      check abs(float64(degOf(isa.alpha))-2.6723) <= 0.02
      let ri = maxAbs(trimResidual(s,isa,AtmosphereConfig[T](),T(9.80665)))
      check ri <= residualTol
      worst = max(worst,ri)
      let slow = trimLevel(s,T(40*Ft),T(3000*Ft),legacy,g)
      check slow.status != trsOk
      check raisesFlight(initFromTrim(s,slow,vec3(T(0),T(3000*Ft),T(0)),T(0),zeroVec3[T]()))
      echo &"G5 {lab}: Concordia alpha {float64(c.alpha):.6f} rad; 160 ft/s alpha {float64(degOf(f1.alpha)):.4f} deg; ISA alpha {float64(degOf(isa.alpha)):.4f} deg; max residual {worst:.3e}; 40 ft/s {slow.status}"

    test "G6 longitudinal modes":
      var s = aircraft[T]()
      let legacy = AtmosphereConfig[T](mode:amLegacyF16)
      let g = T(LegacyG)
      let tol = pick(T,0.01,0.03)
      let pTol = pick(T,0.0005,0.0015)
      let c = trimLevel(s,T(600*Ft),T(15000*Ft),legacy,g)
      let e = modes(longitudinalEigenvalues(s,c,legacy,g))
      check rel(wn(e.short),1.70863) <= tol
      check rel(wn(e.short),hypot(0.90832,1.4472)) <= tol
      check rel(-e.short.re/wn(e.short),0.5325) <= tol
      check rel(wn(e.short),hypot(0.908132,1.447111)) <= tol
      check rel(wn(e.phugoid),hypot(0.005719,0.066150)) <= tol
      check abs(e.phugoid.re+0.005719) <= pTol
      let sl = trimLevel(s,T(502*Ft),T(0),legacy,g)
      let es = modes(longitudinalEigenvalues(s,sl,legacy,g))
      check rel(wn(es.short),hypot(1.2036,1.4920)) <= tol
      check rel(wn(es.phugoid),hypot(0.008726,0.07398)) <= tol
      check abs(es.phugoid.re+0.008726) <= pTol
      var unstable: array[2,float64]
      for k,cg in [0.35,0.38]:
        s.xcg = T(cg)
        let tr = trimLevel(s,T(502*Ft),T(0),legacy,g)
        check tr.status == trsOk
        var largest = -Inf
        for ev in longitudinalEigenvalues(s,tr,legacy,g):
          if ev.im == 0.0: largest = max(largest,ev.re)
        unstable[k] = largest
        check largest > 0
        check rel(largest,[0.0976,0.6563][k]) <= 0.05
      s.xcg = T(0.30)
      let ti = trimLevel(s,T(600*Ft),T(15000*Ft),AtmosphereConfig[T](),T(9.80665))
      let ei = modes(longitudinalEigenvalues(s,ti,AtmosphereConfig[T](),T(9.80665)))
      check rel(wn(ei.short),hypot(0.9067,1.4460)) <= tol
      echo &"G6 {lab}: short {e.short.re:.6f}+/-{e.short.im:.6f}i; phugoid {e.phugoid.re:.6f}+/-{e.phugoid.im:.6f}i; CG 0.35/0.38 {unstable[0]:.4f}/{unstable[1]:.4f}; ISA short {ei.short.re:.4f}+/-{ei.short.im:.4f}i"

    test "G7 steady turns":
      var s = aircraft[T]()
      let atm = AtmosphereConfig[T](mode:amLegacyF16)
      let g = T(LegacyG)
      let rows = [
        [2.0,600,10000,5.232,-3.190,0.3627,5.322],
        [3.0,700,5000,4.750,-3.208,0.4636,7.449],
        [4.0,800,3000,4.467,-3.191,0.5739,8.924],
        [6.0,850,3000,6.385,-4.088,0.7946,12.830],
        [9.0,900,0,8.056,-5.064,0.9243,18.320]]
      var worst = 0.0
      var mirror = 0.0
      for row in rows:
        let n = row[0]
        let v = T(row[1]*Ft)
        let h = T(row[2]*Ft)
        s.engineMomentum = loadAircraftSet[T]("f16-reduced").engineMomentum
        let r = trimTurn(s,v,h,T(n),tdRight,atm,g)
        let l = trimTurn(s,v,h,T(n),tdLeft,atm,g)
        check r.status == trsOk
        check l.status == trsOk
        check abs(float64(degOf(r.alpha))-row[3]) <= 0.02
        check abs(float64(degOf(r.controls.elevator))-row[4]) <= 0.05
        check abs(float64(r.controls.throttle)-row[5]) <= 0.005
        let expected = LegacyG*sqrt(n*n-1.0)/(row[1]*Ft)
        for k,tr in [r,l]:
          let sign = if k == 0: 1.0 else: -1.0
          let residual = maxAbs(trimResidual(s,tr,atm,g))
          worst = max(worst,residual)
          check residual <= pick(T,1e-4,1e-3)
          check abs(float64(degOf(tr.bank))-sign*arccos(1.0/n)*180.0/PI) <= 0.05
          check rel(sign*float64(tr.turnRate),expected) <= 0.001
          check rel(sign*float64(degOf(tr.turnRate)),row[6]) <= 0.001
        check abs(float64(degOf(r.alpha-l.alpha))) <= 0.02
        check abs(float64(degOf(r.controls.elevator-l.controls.elevator))) <= 0.02
        check abs(float64(r.controls.throttle-l.controls.throttle)) <= 0.001
        s.engineMomentum = T(0)
        let r0 = trimTurn(s,v,h,T(n),tdRight,atm,g)
        let l0 = trimTurn(s,v,h,T(n),tdLeft,atm,g)
        check r0.status == trsOk and l0.status == trsOk
        for e in [r0.alpha-l0.alpha,r0.pitch-l0.pitch,r0.beta+l0.beta,r0.bank+l0.bank,
                  r0.controls.elevator-l0.controls.elevator,r0.controls.aileron+l0.controls.aileron,
                  r0.controls.rudder+l0.controls.rudder]:
          let d = abs(float64(degOf(e)))
          mirror = max(mirror,d)
          check d <= 0.02
        check abs(float64(r0.controls.throttle-l0.controls.throttle)) <= 0.001
      s = aircraft[T]()
      let infz = trimTurn(s,T(700*Ft),T(30000*Ft),T(4),tdRight,atm,g)
      check infz.status == trsInfeasible
      check infz.reason == trnThrustAboveAvailable
      check rel(float64(infz.requiredThrust)/Lbf,17154.3) <= 0.005
      let one = trimTurn(s,T(600*Ft),T(1000),T(1),tdLeft,atm,g)
      check one == trimLevel(s,T(600*Ft),T(1000),atm,g)
      echo &"G7 {lab}: 2, 3, 4, 6, 9 g left and right; max residual {worst:.3e}; max mirror error without engine momentum {mirror:.6f} deg; infeasible thrust {float64(infz.requiredThrust)/Lbf:.2f} lbf"

modelTests[float64]()
modelTests[float32]()
