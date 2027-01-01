## Straight 3D Euler-Bernoulli beam along +x with 12-DOF Hermite elements.
## Node DOFs: (u, v, w, thetaX, thetaY, thetaZ). Right-handed rotations:
## dv/dx = thetaZ, dw/dx = -thetaY. Matrices are row-major and computed in float64.
import std/math

type
  BeamProperties* = object
    length*, young*, shear*, area*, iy*, iz*, torsion*, density*: float64
    polarInertia*: float64   ## second polar moment for torsional mass; 0 uses `torsion`

  BeamMatrices*[T: SomeFloat] = object
    elements*: int
    n*: int                  ## dimension stored
    clamped*: bool           ## true: root node eliminated, first stored DOF is node 1
    k*, m*, g1*, g2*: seq[T]
    ## g1: ∫ rho A (L^2-x^2)/2 (v'^2+w'^2) dx; g2: ∫ rho A (L-x) (v'^2+w'^2) dx

  BeamElement* = object
    k*, m*, g1*, g2*: array[144, float64]

func beamFinite(x: float64): bool {.inline.} = classify(x) notin {fcNan, fcInf, fcNegInf}

func initBeamProperties*(length, young, shear, area, iy, iz, torsion, density: float64;
                         polarInertia = 0.0): BeamProperties =
  BeamProperties(length: length, young: young, shear: shear, area: area, iy: iy, iz: iz,
                 torsion: torsion, density: density, polarInertia: polarInertia)

func effectivePolarInertia*(p: BeamProperties): float64 {.inline.} =
  if p.polarInertia > 0.0: p.polarInertia else: p.torsion

func validateBeam*(p: BeamProperties; elements: int) =
  if elements < 1 or elements > 1000:
    raise newException(ValueError, "beam: element count must be in 1..1000")
  for x in [p.length, p.young, p.shear, p.area, p.iy, p.iz, p.torsion, p.density]:
    if not beamFinite(x) or x <= 0.0:
      raise newException(ValueError, "beam: dimensions and material properties must be finite and positive")
  if not beamFinite(p.polarInertia) or p.polarInertia < 0.0:
    raise newException(ValueError, "beam: polar inertia must be finite and non-negative")

func hermite*(xi, length: float64): tuple[n, d: array[4, float64]] =
  ## Cubic Hermite shape functions and their x derivatives at xi in [0, 1].
  result.n = [1.0 - 3.0*xi*xi + 2.0*xi*xi*xi, length*(xi - 2.0*xi*xi + xi*xi*xi),
              3.0*xi*xi - 2.0*xi*xi*xi, length*(-xi*xi + xi*xi*xi)]
  result.d = [(-6.0*xi + 6.0*xi*xi)/length, 1.0 - 4.0*xi + 3.0*xi*xi,
              (6.0*xi - 6.0*xi*xi)/length, -2.0*xi + 3.0*xi*xi]

func beamDisplacementShape*(xi, length: float64): array[3, array[12, float64]] =
  ## Displacement interpolation: shape[component][dof].
  let h = hermite(xi, length).n
  result[0][0] = 1.0-xi
  result[0][6] = xi
  result[1][1] = h[0]
  result[1][5] = h[1]
  result[1][7] = h[2]
  result[1][11] = h[3]
  result[2][2] = h[0]
  result[2][4] = -h[1]
  result[2][8] = h[2]
  result[2][10] = -h[3]

func beamElement*(p: BeamProperties; elements, element: int): BeamElement =
  ## Element matrices. Translational mass omits rotary inertia; torsion carries
  ## the polar inertia. Geometric stiffness uses three-point Gauss quadrature.
  validateBeam(p, elements)
  if element < 0 or element >= elements: raise newException(ValueError, "beam: element index out of range")
  let l = p.length / float64(elements)
  let x0 = float64(element)*l
  let ke = [[12.0, 6.0*l, -12.0, 6.0*l],
            [6.0*l, 4.0*l*l, -6.0*l, 2.0*l*l],
            [-12.0, -6.0*l, 12.0, -6.0*l],
            [6.0*l, 2.0*l*l, -6.0*l, 4.0*l*l]]
  let me2 = [
    [156.0, 22.0*l, 54.0, -13.0*l],
    [22.0*l, 4.0*l*l, 13.0*l, -3.0*l*l],
    [54.0, 13.0*l, 156.0, -22.0*l],
    [-13.0*l, -3.0*l*l, -22.0*l, 4.0*l*l]]
  const iyIdx = [1, 5, 7, 11]
  const izIdx = [2, 4, 8, 10]
  const sz = [1.0, -1.0, 1.0, -1.0]
  for a in 0 ..< 4:
    for b in 0 ..< 4:
      result.k[iyIdx[a]*12+iyIdx[b]] = p.young*p.iz/(l*l*l)*ke[a][b]
      result.m[iyIdx[a]*12+iyIdx[b]] = p.density*p.area*l/420.0*me2[a][b]
      result.k[izIdx[a]*12+izIdx[b]] = sz[a]*sz[b]*p.young*p.iy/(l*l*l)*ke[a][b]
      result.m[izIdx[a]*12+izIdx[b]] = sz[a]*sz[b]*p.density*p.area*l/420.0*me2[a][b]
  let lin = [0, 6]
  let tor = [3, 9]
  let sgn = [1.0, -1.0]
  for a in 0 ..< 2:
    for b in 0 ..< 2:
      result.k[lin[a]*12+lin[b]] = sgn[a]*sgn[b]*p.young*p.area/l
      result.k[tor[a]*12+tor[b]] = sgn[a]*sgn[b]*p.shear*p.torsion/l
      let mass = (if a == b: 2.0 else: 1.0)*l/6.0
      result.m[lin[a]*12+lin[b]] = p.density*p.area*mass
      result.m[tor[a]*12+tor[b]] = p.density*p.effectivePolarInertia*mass
  let gp = [-sqrt(3.0/5.0), 0.0, sqrt(3.0/5.0)]
  let gw = [5.0/9.0, 8.0/9.0, 5.0/9.0]
  for g in 0 ..< 3:
    let xi = (gp[g]+1.0)/2.0
    let x = x0 + xi*l
    let wt = gw[g]*l/2.0
    let n1 = p.density*p.area*(p.length*p.length-x*x)/2.0
    let n2 = p.density*p.area*(p.length-x)
    let d = hermite(xi, l).d
    for a in 0 ..< 4:
      for b in 0 ..< 4:
        result.g1[iyIdx[a]*12+iyIdx[b]] += wt*n1*d[a]*d[b]
        result.g2[iyIdx[a]*12+iyIdx[b]] += wt*n2*d[a]*d[b]
        result.g1[izIdx[a]*12+izIdx[b]] += sz[a]*sz[b]*wt*n1*d[a]*d[b]
        result.g2[izIdx[a]*12+izIdx[b]] += sz[a]*sz[b]*wt*n2*d[a]*d[b]

func assembleBeam*(T: typedesc[SomeFloat]; p: BeamProperties; elements: int; clamped = true): BeamMatrices[T] =
  ## Assembles the global matrices. With `clamped`, node 0 is fully fixed and removed.
  validateBeam(p, elements)
  let shift = if clamped: 6 else: 0
  let n = 6*(elements+1)-shift
  result = BeamMatrices[T](elements: elements, n: n, clamped: clamped)
  var k = newSeq[float64](n*n)
  var m = newSeq[float64](n*n)
  var g1 = newSeq[float64](n*n)
  var g2 = newSeq[float64](n*n)
  for e in 0 ..< elements:
    let el = beamElement(p, elements, e)
    for a in 0 ..< 12:
      let i = 6*e+a-shift
      if i < 0: continue
      for b in 0 ..< 12:
        let j = 6*e+b-shift
        if j < 0: continue
        k[i*n+j] += el.k[a*12+b]
        m[i*n+j] += el.m[a*12+b]
        g1[i*n+j] += el.g1[a*12+b]
        g2[i*n+j] += el.g2[a*12+b]
  # Quadrature evaluates both triangles independently; remove roundoff asymmetry.
  for i in 0 ..< n:
    for j in i+1 ..< n:
      let a1 = 0.5*(g1[i*n+j]+g1[j*n+i])
      let a2 = 0.5*(g2[i*n+j]+g2[j*n+i])
      g1[i*n+j] = a1
      g1[j*n+i] = a1
      g2[i*n+j] = a2
      g2[j*n+i] = a2

  result.k = newSeq[T](n*n)
  result.m = newSeq[T](n*n)
  result.g1 = newSeq[T](n*n)
  result.g2 = newSeq[T](n*n)
  for i in 0 ..< n*n:
    if not (beamFinite(k[i]) and beamFinite(m[i]) and beamFinite(g1[i]) and beamFinite(g2[i])):
      raise newException(ValueError, "beam: coefficients overflow")
    result.k[i] = T(k[i])
    result.m[i] = T(m[i])
    result.g1[i] = T(g1[i])
    result.g2[i] = T(g2[i])
    if not (beamFinite(float64(result.k[i])) and beamFinite(float64(result.m[i])) and
            beamFinite(float64(result.g1[i])) and beamFinite(float64(result.g2[i]))):
      raise newException(ValueError, "beam: coefficients exceed scalar range")

func beamDof*[T: SomeFloat](b: BeamMatrices[T]; node, component: int): int {.inline.} =
  ## Stored index of a nodal DOF, or -1 for an eliminated clamped root.
  if b.clamped and node == 0: -1
  else: 6*node + component - (if b.clamped: 6 else: 0)

type
  BeamField* = enum
    bfAxial, bfY, bfZ, bfTorsion

func beamFieldOf*(component: int): BeamField =
  ## Displacement field generated by a nodal DOF.
  case component
  of 0: bfAxial
  of 1, 5: bfY
  of 2, 4: bfZ
  of 3: bfTorsion
  else: raise newException(ValueError, "beam: invalid DOF component")
