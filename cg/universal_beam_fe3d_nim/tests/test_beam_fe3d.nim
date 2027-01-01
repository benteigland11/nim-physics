import std/[unittest, math]
import beam_fe3d_lib

proc props(): BeamProperties =
  initBeamProperties(4.0, 2.0e11, 8.0e10, 0.02, 3.0e-5, 5.0e-5, 6.0e-5, 7800.0)

proc verify[T: SomeFloat](tol: float64) =
  suite "beam finite elements " & $T:
    let p = props()
    test "shape functions interpolate nodes and retain unity partition":
      let a = beamDisplacementShape(0.0, 2.0)
      let b = beamDisplacementShape(1.0, 2.0)
      for c in 0 ..< 3:
        for d in 0 ..< 12:
          check abs(a[c][d]-(if d == c: 1.0 else: 0.0)) < 1e-14
          check abs(b[c][d]-(if d == c+6: 1.0 else: 0.0)) < 1e-14
          check abs(beamDisplacementShape(0.37, 2.0)[c][c] +
                    beamDisplacementShape(0.37, 2.0)[c][c+6]-1.0) < 1e-14

    test "mass and geometric stiffness of uniform and linear fields":
      let nElements = 4
      let b = assembleBeam(T, p, nElements, clamped = false)
      let n = b.n
      check n == 30
      var u = newSeq[float64](n)
      for node in 0 .. nElements:
        u[b.beamDof(node, 1)] = 1.0
      proc quad(a: seq[T]; x: seq[float64]): float64 =
        for i in 0 ..< n:
          for j in 0 ..< n: result += x[i]*float64(a[i*n+j])*x[j]
      let totalMass = p.density*p.area*p.length
      check abs(quad(b.m, u)-totalMass)/totalMass < tol
      check abs(quad(b.k, u))/totalMass < tol
      for node in 0 .. nElements:
        u[b.beamDof(node, 1)] = p.length*float64(node)/float64(nElements)
        u[b.beamDof(node, 5)] = 1.0
      # Integral over [0,L] of (L^2-x^2)/2 = L^3/3
      let g1 = totalMass*p.length*p.length/3.0
      # Integral over [0,L] of (L-x) = L^2/2
      let g2 = totalMass*p.length/2.0
      check abs(quad(b.g1, u)-g1)/g1 < tol
      check abs(quad(b.g2, u)-g2)/g2 < tol
      check abs(quad(b.k, u))/(p.young*p.iz/p.length) < tol

    test "axial, bending and torsional element energy":
      let b = assembleBeam(T, p, 1, clamped = true)
      let n = b.n
      check n == 6
      check b.beamDof(0, 0) == -1
      func energy(a, c: int): float64 = float64(b.k[a*n+c])
      check abs(energy(0,0)/(p.young*p.area/p.length)-1.0) < tol
      check abs(energy(1,1)/(12.0*p.young*p.iz/pow(p.length,3.0))-1.0) < tol
      check abs(energy(2,2)/(12.0*p.young*p.iy/pow(p.length,3.0))-1.0) < tol
      check abs(energy(3,3)/(p.shear*p.torsion/p.length)-1.0) < tol
      let polar = p.density*p.torsion*p.length/3.0
      check abs(float64(b.m[3*n+3])/polar-1.0) < tol

    test "assembled matrices are symmetric":
      let b = assembleBeam(T, p, 3)
      for i in 0 ..< b.n:
        for j in 0 ..< b.n:
          check b.k[i*b.n+j] == b.k[j*b.n+i]
          check b.m[i*b.n+j] == b.m[j*b.n+i]
          check b.g1[i*b.n+j] == b.g1[j*b.n+i]
          check b.g2[i*b.n+j] == b.g2[j*b.n+i]

verify[float32](1e-5)
verify[float64](1e-10)

suite "beam validation":
  test "invalid dimensions and elements":
    var p = props()
    expect ValueError:
      discard assembleBeam(float64, p, 0)
    expect ValueError:
      discard beamElement(p, 2, 2)
    expect ValueError:
      discard beamFieldOf(6)
    p.length = 0.0
    expect ValueError:
      discard assembleBeam(float64, p, 2)
    p = props()
    p.density = NaN
    expect ValueError:
      discard assembleBeam(float32, p, 2)
  test "field classification and polar inertia override":
    check beamFieldOf(0) == bfAxial
    check beamFieldOf(5) == bfY
    check beamFieldOf(4) == bfZ
    check beamFieldOf(3) == bfTorsion
    let p = initBeamProperties(1, 2, 3, 4, 5, 6, 7, 8, polarInertia = 11)
    check p.effectivePolarInertia == 11.0
