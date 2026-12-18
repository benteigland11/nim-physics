import std/[math, strformat, strutils]
import ../../src/nim_physics/math/[scalar, vec3, mat3, quat]
import ./aba_proto

proc testT4Diag() =
  type T = float64
  var art = initArticulation[T](true)
  let i0 = mat3FromColumns(vec3(0.4, 0.0, 0.0), vec3(0.0, 0.5, 0.0), vec3(0.0, 0.0, 0.6))
  let i1 = mat3FromColumns(vec3(0.1, 0.0, 0.0), vec3(0.0, 0.15, 0.0), vec3(0.0, 0.0, 0.2))
  let l0 = art.addLink(-1, ajkFixed, vec3(0.0, 0.0, 1.0), identitySpatialTransform[T](), 5.0, vec3(0.05, -0.02, 0.03), i0)
  let l1 = art.addLink(l0, ajkSpherical, vec3(0.0, 1.0, 0.0),
    SpatialTransform[T](E: identity3[T](), r: vec3(0.4, 0.1, -0.1)), 1.5, vec3(0.2, 0.0, 0.0), i1)
  discard art.addLink(l1, ajkRevolute, vec3(0.0, 0.0, 1.0),
    SpatialTransform[T](E: identity3[T](), r: vec3(0.4, 0.0, 0.0)), 1.0, vec3(0.2, 0.0, 0.0), i1 * 0.6)

  art.basePos = vec3(1.0, -0.5, 0.25)
  art.baseRot = normalize(quatFromAxisAngle(normalize(vec3(1.0, 1.0, 1.0)), 0.5))
  art.baseVel = spatialVec(vec3(0.3, -0.2, 0.4), vec3(0.5, -0.3, 0.2))
  art.tau[0] = 2.0; art.tau[1] = -1.5; art.tau[2] = 1.0; art.tau[3] = 2.5

  let gZero = zeroVec3[T]()
  let m0 = computeEnergyAndMomentum(art, gZero)
  echo fmt"Initial P=({m0.P.x:.6f}, {m0.P.y:.6f}, {m0.P.z:.6f})  L=({m0.L.x:.6f}, {m0.L.y:.6f}, {m0.L.z:.6f})"

  # Check single tiny step dt = 1e-6 to get dP/dt and dL/dt!
  var artTiny = art
  let dtTiny = 1e-6
  stepSymplecticEuler(artTiny, gZero, dtTiny)
  let m1 = computeEnergyAndMomentum(artTiny, gZero)
  let dPdt = (m1.P - m0.P) * (1.0 / dtTiny)
  let dLdt = (m1.L - m0.L) * (1.0 / dtTiny)
  echo fmt"dt=1e-6: |dP/dt|={length(dPdt):.3e}  |dL/dt|={length(dLdt):.3e}"

  # Now check with tau = 0 (pure free-floating articulated tumble)
  var artFree = art
  for k in 0 ..< artFree.tau.len: artFree.tau[k] = 0.0
  let mf0 = computeEnergyAndMomentum(artFree, gZero)
  stepSymplecticEuler(artFree, gZero, dtTiny)
  let mf1 = computeEnergyAndMomentum(artFree, gZero)
  echo fmt"tau=0 dt=1e-6: |dP/dt|={length((mf1.P - mf0.P) * (1.0/dtTiny)):.3e}  |dL/dt|={length((mf1.L - mf0.L) * (1.0/dtTiny)):.3e}"

  # Check 2s at dt=1/240 with zero torque vs nonzero torque, AND check single-link floating body!
  var art1 = initArticulation[T](true)
  discard art1.addLink(-1, ajkFixed, vec3(0.0, 0.0, 1.0), identitySpatialTransform[T](), 5.0, vec3(0.05, -0.02, 0.03), i0)
  art1.basePos = art.basePos; art1.baseRot = art.baseRot; art1.baseVel = art.baseVel
  let s0 = computeEnergyAndMomentum(art1, gZero)
  stepSymplecticEuler(art1, gZero, dtTiny)
  let s1 = computeEnergyAndMomentum(art1, gZero)
  echo fmt"1-link floating dt=1e-6: |dP/dt|={length((s1.P - s0.P) * (1.0/dtTiny)):.3e}  |dL/dt|={length((s1.L - s0.L) * (1.0/dtTiny)):.3e}"

proc testT3Diag() =
  type T = float64
  let g = vec3(0.0, -9.81, 0.0)
  for (label, dt, substeps, arm, damp, heavyBase) in [
    ("10000:1 heavy-tip 60Hz 4-sub", 1.0/60.0, 4, 0.0, 0.0, false),
    ("10000:1 heavy-tip 60Hz 1-sub arm=0.01", 1.0/60.0, 1, 0.01, 0.0, false),
    ("10000:1 heavy-tip 60Hz 1-sub damp=0.1", 1.0/60.0, 1, 0.0, 0.1, false),
    ("10000:1 heavy-base 60Hz 1-sub", 1.0/60.0, 1, 0.0, 0.0, true),
    ("1000:1 heavy-tip 60Hz 4-sub", 1.0/60.0, 4, 0.0, 0.0, false),
  ]:
    var art = initArticulation[T](false)
    let L = 0.5
    var parent = -1
    for k in 0 ..< 10:
      let mass = if heavyBase: (if k == 0: 1000.0 else: 0.1)
                 elif label.startsWith("1000:1"): (if k == 9: 100.0 else: 0.1)
                 else: (if k == 9: 1000.0 else: 0.1)
      let iL = mat3FromColumns(vec3(mass*L*L/12.0, 0.0, 0.0), vec3(0.0, mass*0.01, 0.0), vec3(0.0, 0.0, mass*L*L/12.0))
      let xt = if k == 0: identitySpatialTransform[T]()
               else: SpatialTransform[T](E: identity3[T](), r: vec3(0.0, -L, 0.0))
      parent = art.addLink(parent, ajkRevolute, vec3(0.0, 0.0, 1.0), xt, mass, vec3(0.0, -L*0.5, 0.0), iL, armature = arm, damping = damp)
    art.q[0] = 0.5
    let e0 = computeEnergyAndMomentum(art, g)
    let E0 = e0.ke + e0.pe
    var maxRelE = 0.0
    var ok = true
    let sdt = dt / float(substeps)
    for step in 0 ..< 180:
      for _ in 0 ..< substeps:
        stepSymplecticEuler(art, g, sdt, implicit = (damp > 0.0))
      let e = computeEnergyAndMomentum(art, g)
      if not isFinite(e.ke) or not isFinite(e.pe): ok = false
      maxRelE = max(maxRelE, abs((e.ke + e.pe) - E0) / max(abs(E0), 1.0))
    echo fmt"  [T3 {label}] finite={ok} maxRelE={maxRelE:.3e}"

testT4Diag()
testT3Diag()
