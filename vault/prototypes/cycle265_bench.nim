## Cycle 265: validation, checkpoint and in-memory rollback cost; determinism hashes.
## nim c -d:release --mm:arc --hints:off -o:build/c265/bench vault/prototypes/cycle265_bench.nim
## Modes: [scene filter] | hash | alloc (-d:nimAllocStats)
import std/[strutils, math, os, monotimes, times, algorithm, tables]
import nim_physics
import cg/universal_bench_stats_nim/src/bench_stats_lib
import cycle265_fixtures
import cycle265_validate

const prec = when defined(f32): "f32" else: "f64"

proc make[T](name: string): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 2
  cfg.enableSleeping = false
  case name
  of "empty":
    result = initWorld[T](cfg)
  of "spheres1000":
    cfg.gravity = zeroVec3[T]()
    result = initWorld[T](cfg)
    for i in 0 ..< 1000:
      discard result.createBody(defaultBodyDef(sphereShape(T(0.2)), btDynamic,
        vec3(T(i mod 10), T((i div 10) mod 10), T(i div 100)), mass = T(1)))
  of "contacts256":
    result = initWorld[T](cfg)
    discard result.createStaticBox(vec3(T(30), T(0.5), T(30)), vec3(T(0), T(-0.5), T(0)))
    for layer in 0 ..< 4:
      for i in 0 ..< 8:
        for j in 0 ..< 8:
          discard result.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)),
            vec3(T(i) * T(1.0), T(0.5) + T(layer), T(j) * T(1.0)), mass = T(1))
  of "gran64", "gran512":
    result = initWorld[T](cfg)
    var gc = initGranularConfig[T]()
    gc.stiffnessScale = T(1e-4)
    var g = initGranularSystem[T](gc)
    let m = g.addGranularMaterial(initGranularMaterial(T(7e10), T(0.22), T(2500), T(0.6), T(0.4)))
    discard g.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
    let n = if name == "gran64": 4 else: 8
    for i in 0 ..< n:
      for j in 0 ..< n:
        for k in 0 ..< n:
          discard g.addGrain(vec3(T(i)*T(0.0195), T(0.0099) + T(k)*T(0.0195), T(j)*T(0.0195)), T(0.01), m)
    discard result.addGranularSystem(g)
  of "mpm216", "mpm1728":
    result = initWorld[T](cfg)
    let n = if name == "mpm216": 6 else: 12
    var mpm = initMlsMpmSystem[T](nx = 24'i32, ny = 24'i32, nz = 24'i32, h = T(0.05),
      origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)), maxSubsteps = 8'i32)
    let mi = mpm.addMpmMaterial(mpmElastic[T](T(2e4), T(0.3)))
    let size = T(n) * T(0.05)
    discard mpm.addMpmBox(vec3(T(0.2), T(0.1), T(0.2)), vec3(T(0.2) + size, T(0.1) + size, T(0.2) + size),
      zeroVec3[T](), T(1000), T(0.05), mi, snapCount = true)
    discard result.addMlsMpmSystem(mpm)
  of "euler16", "euler32":
    result = initWorld[T](cfg)
    let n = if name == "euler16": 16 else: 32
    var ec = defaultEulerianConfig[T](n, n, n, T(0.2))
    ec.buoyAlpha = T(1)
    var f = initEulerianFluid[T](ec)
    let mid = T(n) * T(0.1)
    f.addSmokeSphere(vec3(mid, mid, mid), mid * T(0.4), T(1), T(1))
    discard result.addEulerianFluid(f)
  of "terrain257":
    result = initWorld[T](cfg)
    let n = 257
    var hs = newSeq[T](n*n)
    for i in 0 ..< hs.len: hs[i] = T(0.01) * sin(T(i mod n) * T(0.1))
    let hf = initHeightField[T](n, n, T(0.25), T(0.25), hs, zeroVec3[T]())
    discard result.createHeightFieldBody(hf)
    discard result.createStaticTriMeshBody(hf.toStaticTriMesh(), pos = vec3(T(100), T(0), T(0)))
    discard result.createSphereBody(T(0.3), vec3(T(2), T(0.3), T(2)), mass = T(1))
  of "ocean":
    result = scene[T]("ocean")
  of "emptyGran":
    result = initWorld[T](cfg)
    discard result.addGranularSystem(initGranularSystem[T]())
  else:
    result = scene[T](name)

proc dtOf[T](name: string): T =
  if name.startsWith("gran"): T(1) / T(2000) else: T(1) / T(60)

proc sizeOf[T](name: string; w: PhysicsWorld[T]): string =
  if name.startsWith("gran") or name == "emptyGran": "grains=" & $w.granularSystems[0].pos.len
  elif name.startsWith("mpm"): "particles=" & $w.mpmSystems[0].core.particles.len
  elif name.startsWith("euler"): "cells=" & $w.eulerianFluids[0].density.len
  elif name == "terrain257": "heights=" & $w.heightFields[0].heights.len & ",triangles=" & $w.staticMeshes[0].indices.len
  else: "bodies=" & $w.arena.len & ",pairs=" & $w.scratch.pairs.len & ",cachedContacts=" & $w.cache.curr.len & "/" & $w.cache.prev.len & ",events=" & $w.lastActiveContacts.len

proc ms(t: MonoTime): float = float((getMonoTime() - t).inNanoseconds) / 1e6
proc med(a: seq[float]): float =
  var b = a
  b.sort()
  b[b.len div 2]


func f4(x: float): string = formatFloat(x, ffDecimal, 5)

proc digest[T](w: PhysicsWorld[T]): string =
  let s = saveWorldBytes(w, allowPartial = true)
  var h = 1469598103934665603'u64
  for b in s.data:
    h = (h xor uint64(b)) * 1099511628211'u64
  toHex(worldStateHash(w)) & "/" & toHex(h)

var sink: int

proc bench(name: string) =
  var a = make[R](name)
  var b = make[R](name)
  let dt = dtOf[R](name)
  var vs = initValidationState(npStrict)
  for _ in 0 ..< 3:
    a.step(dt)
    discard b.guardedStep(vs, dt)
  var st, gs, pre, post, save, restore, copyT: seq[float]
  var cp = initWorldCheckpoint[R]()
  let se = a.saveCheckpoint(cp)
  var saveStatus = se
  if se != seOk: saveStatus = a.saveCheckpoint(cp, allowPartial = true)

  var reps = 1
  while reps < 4096:
    let t = getMonoTime()
    for _ in 0 ..< reps:
      if checkWorldFinite(a, dt, npPreStep).fault == nfNone: inc sink
    if ms(t) >= 1.0: break
    reps *= 4

  var batch = 1
  block:
    let t = getMonoTime()
    a.step(dt)
    discard b.guardedStep(vs, dt)
    let one = ms(t) / 2.0
    while batch < 128 and one * float(batch) < 2.0:
      batch *= 2

  for round in 0 ..< 7:
    if round mod 2 == 0:
      var t = getMonoTime()
      for _ in 0 ..< batch: a.step(dt)
      st.add ms(t) / float(batch)
      t = getMonoTime()
      for _ in 0 ..< batch: discard b.guardedStep(vs, dt)
      gs.add ms(t) / float(batch)
    else:
      var t = getMonoTime()
      for _ in 0 ..< batch: discard b.guardedStep(vs, dt)
      gs.add ms(t) / float(batch)
      t = getMonoTime()
      for _ in 0 ..< batch: a.step(dt)
      st.add ms(t) / float(batch)

    var t = getMonoTime()
    for _ in 0 ..< reps:
      if checkWorldFinite(a, dt, npPreStep).fault == nfNone: inc sink
    pre.add ms(t) / float(reps)
    t = getMonoTime()
    for _ in 0 ..< reps:
      if checkWorldFinite(a, dt, npPostStep).fault == nfNone: inc sink
    post.add ms(t) / float(reps)

    if saveStatus == seOk:
      t = getMonoTime()
      let e = a.saveCheckpoint(cp, allowPartial = true)
      save.add ms(t)
      doAssert e == seOk

    t = getMonoTime()
    var c = a
    copyT.add ms(t)
    c.step(R(0))
    if c.arena.len < 0: inc sink

    if saveStatus == seOk:
      t = getMonoTime()
      let e2 = a.restoreCheckpoint(cp)
      restore.add ms(t)
      doAssert e2 == seOk

  var noStatic, noStaticStep: seq[float]
  if name == "terrain257":
    var vg = initValidationState(npStrict, staticGeometry = false)
    for _ in 0 ..< 7:
      let t = getMonoTime()
      for _ in 0 ..< 20:
        discard b.guardedStep(vg, dt)
      noStaticStep.add ms(t) / 20.0
      for _ in 0 ..< 20:
        a.step(dt)
    for _ in 0 ..< 7:
      let t = getMonoTime()
      for _ in 0 ..< 20:
        if checkWorldFinite(a, dt, npPreStep, false).fault == nfNone: inc sink
      noStatic.add ms(t) / 20

  let s = med(st)
  let p = med(pre) + med(post)
  echo prec, "|bench|", name, "|", sizeOf(name, a),
    "|step=", f4(s),
    "|guarded=", f4(med(gs)),
    "|pre=", f4(med(pre)),
    "|post=", f4(med(post)),
    "|scanPct=", formatFloat(100.0*p/s, ffDecimal, 2),
    "|guardedPct=", formatFloat(100.0*(med(gs)-s)/s, ffDecimal, 2),
    "|save=", (if save.len > 0: f4(med(save)) else: $saveStatus),
    "|restore=", (if restore.len > 0: f4(med(restore)) else: "-"),
    "|copy=", f4(med(copyT)),
    "|bytes=", checkpointLen(cp),
    "|strictSave=", se,
    "|same=", (digest(a) == digest(b)),
    (if noStatic.len > 0: "|preWithoutStatic=" & f4(med(noStatic)) & "|guardedWithoutStatic=" & f4(med(noStaticStep)) else: "")
  flushFile(stdout)

proc allocs(name: string) =
  var a = make[R](name)
  var b = make[R](name)
  let dt = dtOf[R](name)
  var vs = initValidationState(npStrict)
  var cp = initWorldCheckpoint[R]()
  for _ in 0 ..< 10:
    a.step(dt)
    discard b.guardedStep(vs, dt)
  discard a.saveCheckpoint(cp, allowPartial = true)
  let base = measureAllocDelta:
    for _ in 0 ..< 10: a.step(dt)
  let guarded = measureAllocDelta:
    for _ in 0 ..< 10: discard b.guardedStep(vs, dt)
  var faults = 0
  let scans = measureAllocDelta:
    for _ in 0 ..< 10:
      if checkWorldFinite(a, dt, npPreStep).fault != nfNone: inc faults
      if checkWorldFinite(a, dt, npPostStep).fault != nfNone: inc faults
  let saves = measureAllocDelta:
    for _ in 0 ..< 10: discard a.saveCheckpoint(cp, allowPartial = true)
  echo prec, "|alloc10|", name, "|base=", base.allocs, "|guarded=", guarded.allocs,
    "|scans=", scans.allocs, "|checkpointSaves=", saves.allocs, "|faults=", faults

proc hashes() =
  for name in ["rigid", "joint", "art", "gran", "mpm", "euler", "rod", "ocean", "em", "aero",
               "vehicle", "orbital", "combined", "fracture", "mesh", "heightfield", "compound",
               "emptyGran", "contacts256", "gran64"]:
    var a = make[R](name)
    var b = make[R](name)
    var c = make[R](name)
    var pool = initForkJoinPool(4)
    let dt = dtOf[R](name)
    var vs = initValidationState(npStrict)
    var d = default(NumericalDiagnostic)
    for _ in 0 ..< 12:
      a.step(dt)
      d = b.guardedStep(vs, dt)
      c.stepParallel(dt, pool)
    pool.shutdown()
    echo prec, "|hash|", name, "|", digest(a), "|guardedSame=", digest(a) == digest(b),
      "|parallelSame=", digest(a) == digest(c), "|bodies=", a.arena.len, "|diag=", describe(d)

proc main() =
  let mode = if paramCount() > 0: paramStr(1) else: "all"
  if mode == "hash":
    hashes()
  elif mode == "alloc":
    for name in ["empty", "spheres1000", "contacts256", "gran64", "mpm216", "euler16", "terrain257", "ocean"]:
      allocs(name)
  else:
    for name in ["empty", "spheres1000", "contacts256", "gran64", "gran512", "mpm216", "mpm1728",
                 "euler16", "euler32", "terrain257", "ocean"]:
      if mode == "all" or mode == name: bench(name)
  echo prec, "|sink=", sink

main()
