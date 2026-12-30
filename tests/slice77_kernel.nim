## Kernel sweep for Slice 77. Compiles against the baseline with -d:s77Baseline.
import std/[math, os, strutils]
import nim_physics
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib
import nim_physics/fluid/eulerian_grid
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib
import ./slice77_trace

type Coupling77* = object
  calls*: int

proc applyExtra*[T: SomeFloat](op: var Coupling77; x: openArray[T]; y: var openArray[T]) =
  inc op.calls
  for i in 0 ..< x.len:
    y[i] += T(0.25) * x[i]

proc bits77*[T: SomeFloat](x: T): uint64 =
  when T is float32: uint64(cast[uint32](x))
  else: cast[uint64](x)

proc same77*[T: SomeFloat](a, b: T): bool = bits77(a) == bits77(b)

proc special77*[T: SomeFloat](): array[6, T] =
  when T is float32:
    let sub = cast[float32](1'u32)
  else:
    let sub = cast[float64](1'u64)
  [T(0), T(-0.0), sub, T(NaN), T(Inf), T(-Inf)]

proc record(rows: var seq[string]; label: string; r: Raw77) =
  rows.add label & "\t" & sha256Hex(r.data)

proc kernel77*[T: SomeFloat](): seq[string] =
  var scratch = initCgScratch[T](GridDims(nx: 4, ny: 5, nz: 6))
  let tol = if T is float32: T(1e-4) else: T(1e-8)
  for dims in [[1, 1, 1], [1, 5, 7], [5, 1, 3], [4, 3, 1], [4, 5, 6]]:
    for boundary in 0 .. 3:
      var g = GridDims(nx: dims[0], ny: dims[1], nz: dims[2])
      case boundary
      of 0: discard
      of 1: g.periodic = [true, true, true]
      of 2:
        g.periodic = [true, false, true]
        g.openSide = [false, false, true, false, false, false]
      else:
        g.openSide = [true, false, false, true, true, false]
      let n = g.cellCount
      scratch.r.setLen(n); scratch.d.setLen(n); scratch.q.setLen(n)
      for kind in 0 .. 2:
        var mask = newSeq[uint8](n)
        for c in 0 ..< n:
          if kind == 0: mask[c] = cellSolid
          elif kind == 1: mask[c] = cellFluid
          else:
            mask[c] = (if (c * 7 + 1) mod 9 == 0: cellOpen
                       elif (c * 5 + 2) mod 7 == 0: cellSolid else: cellFluid)
        var r: Raw77
        for variant in 0 .. 5:
          var rhs, x = newSeq[T](n)
          for c in 0 ..< n:
            if variant != 0:
              rhs[c] = T(float((c * 37) mod 101 - 50)) / T(50)
            if variant in [2, 3, 5]:
              x[c] = T(float((c * 13) mod 17)) / T(100)
            elif c mod 2 == 0:
              x[c] = T(-0.0)
          let maxIter = case variant
            of 1: 0
            of 2: 1
            of 3: 20
            else: 12
          var xo = x
          let a = cgSolve(g, mask, rhs, x, tol, maxIter, scratch)
          var op = Coupling77()
          var noOp = NoExtraOp()
          var xn = xo
          let b =
            if variant == 5: cgSolveOp(g, mask, rhs, xo, tol, maxIter, scratch, op)
            else: cgSolveOp(g, mask, rhs, xo, tol, maxIter, scratch, noOp)
          doAssert b.iterations >= 0
          if variant != 5:
            doAssert a.iterations == b.iterations
            doAssert same77(a.relResidual, b.relResidual), "plain/operator residual mismatch"
            for c in 0 ..< n:
              doAssert same77(x[c], xo[c]), "plain/operator solution mismatch"
          discard xn.len
          r.raw x; r.raw xo
          r.raw a.iterations; r.raw a.relResidual
          r.raw b.iterations; r.raw b.relResidual; r.raw op.calls
        var initial = newSeq[T](n)
        for c in 0 ..< n:
          initial[c] = if mask[c] == cellFluid: T(c + 1) else: T(NaN)
        var y, z = newSeq[T](n)
        applyPoisson(g, mask, initial, y)
        applyPoissonCached(g, mask, initial, z, scratch)
        for c in 0 ..< n:
          doAssert same77(y[c], z[c]), "cached Poisson mismatch"
        r.raw y
        result.record([$T, "poisson", $dims, $boundary, $kind].join("\t"), r)

      var nr: Raw77
      for k in 0 ..< g.nz:
        for j in 0 ..< g.ny:
          for i in 0 ..< g.nx:
            let c = g.cellIndex(i, j, k)
            for axis in 0 .. 2:
              for dir in [-1, 1]:
                var q = [i, j, k]
                q[axis] += dir
                var expected = -1
                if q[axis] < 0:
                  if g.periodic[axis]: q[axis] = dims[axis] - 1
                elif q[axis] >= dims[axis]:
                  if g.periodic[axis]: q[axis] = 0
                if q[axis] >= 0 and q[axis] < dims[axis]:
                  expected = g.cellIndex(q[0], q[1], q[2])
                when not defined(s77Baseline):
                  doAssert cellNeighborAt(g, c, i, j, k, axis, dir) == expected
                nr.raw expected
      for a in 0 .. 2:
        var fd = dims
        inc fd[a]
        for k in 0 ..< fd[2]:
          for j in 0 ..< fd[1]:
            for i in 0 ..< fd[0]:
              for b in 0 .. 2:
                for dir in [-1, 1]:
                  var q = [i, j, k]
                  q[b] += dir
                  var inside = true
                  if q[b] < 0 or q[b] >= dims[b] + (if b == a: 1 else: 0) or
                     (b == a and g.periodic[b] and q[b] == dims[b]):
                    if g.periodic[b]:
                      if q[b] < 0: q[b] = dims[b] - 1
                      else: q[b] = 0
                    else: inside = false
                  var expected = -1
                  if inside:
                    expected = case a
                      of 0: g.uIndex(q[0], q[1], q[2])
                      of 1: g.vIndex(q[0], q[1], q[2])
                      else: g.wIndex(q[0], q[1], q[2])
                  when not defined(s77Baseline):
                    doAssert faceNeighborAt(g, a, [i, j, k], b, dir) == expected
                  nr.raw expected
      result.record([$T, "neighbors", $dims, $boundary].join("\t"), nr)

  let special = special77[T]()
  for si, value in special:
    var g = GridDims(nx: 3, ny: 2, nz: 2)
    if si mod 2 == 1: g.openSide = [true, true, false, false, false, false]
    let n = g.cellCount
    let mask = newSeq[uint8](n)
    scratch.r.setLen(n); scratch.d.setLen(n); scratch.q.setLen(n)
    var rhs = newSeq[T](n)
    var x = newSeq[T](n)
    for c in 0 ..< n:
      rhs[c] = T(c - 3)
      x[c] = T(0)
    rhs[n div 2] = value
    x[1] = value
    var r: Raw77
    var y = newSeq[T](n)
    applyPoisson(g, mask, x, y)
    r.raw y
    let a = cgSolve(g, mask, rhs, x, tol, 8, scratch)
    r.raw x; r.raw a.iterations; r.raw a.relResidual
    var op = Coupling77()
    x = newSeq[T](n)
    let b = cgSolveOp(g, mask, rhs, x, tol, 8, scratch, op)
    r.raw x; r.raw b.iterations; r.raw b.relResidual
    result.record([$T, "special", $si].join("\t"), r)

  for regime in 0 .. 2:
    var ec = defaultEulerianConfig[T](4, 5, 3, T(0.25))
    for a in 0 .. 2:
      if regime == 1 or (regime == 2 and a == 1):
        ec.boundary[2*a] = ebPeriodic
        ec.boundary[2*a+1] = ebPeriodic
      else:
        ec.boundary[2*a] = ebSolidWall
        ec.boundary[2*a+1] = ebOpen
    var f = initEulerianFluid[T](ec)
    for si in -1 .. 5:
      proc fill(dst: var seq[T]; si: int; value: T; offset: int) =
        for i in 0 ..< dst.len:
          dst[i] = T(float((i * 11 + offset) mod 23 - 11)) / T(8)
          if si >= 0 and i mod 3 == 0: dst[i] = value
      let value = if si >= 0: special[si] else: T(0)
      fill(f.u, si, value, 1)
      fill(f.v, si, value, 5)
      fill(f.w, si, value, 9)
      var positions: seq[array[3, T]]
      for x in [-1.25, 0.0, 0.25, 1.75, 2.5, 4.0, 5.5]:
        for y in [-0.75, 0.0, 1.5, 2.75, 5.0, 6.25]:
          for z in [-2.0, 0.0, 1.25, 2.5, 3.0, 4.5]:
            positions.add [T(x), T(y), T(z)]
      var r: Raw77
      for c in 0 .. 2:
        for pos in positions:
          when defined(s77Baseline):
            let full = f.sampleBaseline77(c, pos)
          else:
            let full = f.sampleEulerianComponent(c, pos)
            let fast = f.sampleEulerianComponent(c, pos, false)
            doAssert same77(full.value, fast.value), "velocity-only sampling mismatch"
            doAssert same77(fast.lo, T(0)) and same77(fast.hi, T(0))
          r.raw full.value; r.raw full.lo; r.raw full.hi
      result.record([$T, "sampling", $regime, $si].join("\t"), r)
    when not defined(s77Baseline):
      for bad in [-1, 3]:
        var raised = false
        try: discard f.sampleEulerianComponent(bad, [T(0), T(0), T(0)])
        except ValueError: raised = true
        doAssert raised

when isMainModule:
  var rows = kernel77[float32]()
  rows.add kernel77[float64]()
  if paramCount() >= 2:
    writeFile(paramStr(1), "# Slice 77 baseline kernel sweep generated at commit " & paramStr(2) &
      "\n" & rows.join("\n") & "\n")
  else:
    echo rows.join("\n")
