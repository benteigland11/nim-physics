import std/[unittest, math]
import mooring_cable3d_lib

proc independentReference[T: SomeFloat](line: var MoorLine[T]; e: int; h: T) =
  let a = e
  let b = e + 1
  let d = line.pos[b] - line.pos[a]
  let len = moorNorm(d)
  if len < T(1e-15): return
  let n = d / len
  let C = len - line.l0
  if C <= T(0) and line.tensionLambda[e] == T(0): return
  let iaA = line.invMPar[a]; let ipA = line.invMPerp[a]
  let iaB = line.invMPar[b]; let ipB = line.invMPerp[b]
  let qA = line.tangent[a]; let qB = line.tangent[b]
  let cA = moorDot(n, qA); let cB = moorDot(n, qB)
  let wa = if iaA == ipA: ipA else: (T(1) - cA * cA) * ipA + (cA * cA) * iaA
  let wb = if iaB == ipB: ipB else: (T(1) - cB * cB) * ipB + (cB * cB) * iaB
  let lt = line.lineType
  let alpha = line.l0 / lt.ea
  let at = alpha / (h * h)
  var beta: T
  if lt.dampingBA >= T(0): beta = lt.dampingBA / line.l0
  else: beta = -lt.dampingBA * sqrt(lt.ea * lt.massPerLen)
  let tau = line.tensionLambda[e]
  var dTau: T
  if beta > T(0):
    let gamma = at * (beta * h * h) / h
    let dCa = moorDot(-n, line.pos[a] - line.prevPos[a]) + moorDot(n, line.pos[b] - line.prevPos[b])
    dTau = (C - at * tau + gamma * dCa) / ((T(1) + gamma) * (wa + wb) + at)
  else:
    dTau = (C - at * tau) / (wa + wb + at)
  let newTau = max(T(0), tau + dTau)
  dTau = newTau - tau
  line.tensionLambda[e] = newTau
  let fImp = n * dTau
  if ipA > T(0) or iaA > T(0):
    if iaA == ipA: line.pos[a] = line.pos[a] + fImp * ipA
    else:
      let fq = qA * moorDot(fImp, qA)
      line.pos[a] = line.pos[a] + fq * iaA + (fImp - fq) * ipA
  if ipB > T(0) or iaB > T(0):
    if iaB == ipB: line.pos[b] = line.pos[b] - fImp * ipB
    else:
      let fq = qB * moorDot(fImp, qB)
      line.pos[b] = line.pos[b] - (fq * iaB + (fImp - fq) * ipB)

proc solveMoorSegment*[T: SomeFloat](line: var MoorLine[T]; e: int; h: T) =
  ## Frozen signature; uses a dry environment (no added mass).
  let env = defaultMoorEnv[T]()
  solveMoorSegmentEnv(line, env, e, h)

proc solveMoorSeabed*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T]; k: int) =
  if not env.seabedEnabled or line.nodePinned(k): return
  let floor = env.seabedY + line.lineType.diameter / T(2) - line.origin.y
  if line.pos[k].y < floor:
    let pen = floor - line.pos[k].y
    line.pos[k].y = floor

proc same[T](a, b: MoorLine[T]): bool =
  func bits(x: T): string =
    when T is float32: $cast[uint32](x) else: $cast[uint64](x)
  for k in 0 ..< a.pos.len:
    if bits(a.pos[k].x) != bits(b.pos[k].x) or bits(a.pos[k].y) != bits(b.pos[k].y) or
       bits(a.pos[k].z) != bits(b.pos[k].z): return false
  for k in 0 ..< a.tensionLambda.len:
    if bits(a.tensionLambda[k]) != bits(b.tensionLambda[k]): return false
  true

proc differential[T: SomeFloat]() =
  let env = defaultMoorEnv[T]()
  for n in [1, 4, 5]:
    for damping in [0.0, 20.0, -0.3]:
      for aniso in 0 .. 1:
        for stretch in [0.6, 1.0, 1.4]:
          var lt = defaultMoorLineType[T]()
          lt.ea = T(2500)
          lt.dampingBA = T(damping)
          var a = initMoorLine(lt, n, T(float(n)), moorVec3(T(0), T(0), T(0)),
                               moorVec3(T(n), T(0), T(0)), env)
          for k in 0 .. n:
            a.prevPos[k] = moorVec3(T(k), T(0), T(0))
            a.pos[k] = moorVec3(T(float(k) * stretch), T(0.03 * float(k mod 2)), T(0))
            a.tangent[k] = moorVec3(T(1), T(0), T(0))
            a.invMPar[k] = (if k == 0: T(0) else: T(0.4))
            a.invMPerp[k] = (if k == 0: T(0) elif aniso == 1: T(0.2) else: T(0.4))
          var b = a
          for iteration in 0 ..< 4:
            let h = T(1.0 / float(120 + iteration))
            if iteration == 2:
              a.lineType.ea *= T(1.5)
              b.lineType.ea *= T(1.5)
            for parity in 0 .. 1:
              solveMoorSweepEnv(a, env, h, parity, n)
              var e = parity
              while e < n:
                independentReference(b, e, h)
                e += 2
            check same(a, b)

  # Every segment returns early: degenerate step size must not be evaluated.
  var lt = defaultMoorLineType[T]()
  var slack = initMoorLine(lt, 4, T(10), moorVec3(T(0), T(0), T(0)),
                           moorVec3(T(1), T(0), T(0)), env)
  for k in 0 .. 4:
    slack.pos[k] = moorVec3(T(float(k) * 0.1), T(0), T(0))
  let before = slack
  solveMoorSweepEnv(slack, env, T(0), 0, 4)
  solveMoorSweepEnv(slack, env, T(0), 1, 4)
  check same(slack, before)

suite "mooring sweeps":
  test "float32 matches original segment arithmetic": differential[float32]()
  test "float64 matches original segment arithmetic": differential[float64]()
