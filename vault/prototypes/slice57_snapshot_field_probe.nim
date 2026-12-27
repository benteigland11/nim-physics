## Slice 57 Slot 1 probe (Cycle 225): read-before-write poisoning for snapshot field classification.
## Ephemeral: run with  nim c -r -d:release --hints:off --path:src vault/prototypes/slice57_snapshot_field_probe.nim
import std/[strformat, strutils, math]
import nim_physics

proc build[T: SomeFloat](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 4
  cfg.enableSleeping = false
  var w = initWorld[T](cfg = cfg, initialBodyCap = 16)
  w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(30))
  addDirectionalJonswapSpectrum(w.marineSystem.env, hs = T(1.0), tp = T(6.5), gamma = T(3.3),
    nFreq = 12, nDir = 4, meanDirRad = T(0.2), spreadS = T(2.0))
  let buoyShape = boxShape(vec3(T(2), T(0.8), T(2)))
  var bDef = defaultBodyDef[T](buoyShape, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(8000))
  bDef.linDamping = T(0.05); bDef.angDamping = T(0.08)
  let buoy = w.createBody(bDef)
  let mIdx = w.marineSystem.attachMarineBody(buoy, hullPartFromShape(buoyShape),
    addedMass = diagonalAddedMass[T](T(2000), T(6000), T(2000), T(3500), T(3500), T(3500)),
    hasAddedMass = true, useFroudeKrylov = true,
    morison = MorisonParams[T](cdLin: T(0.2), cdQuad: T(0.8), cdAng: T(0.4), areaRef: T(4), lengthRef: T(4)))
  when defined(withProny):
    discard w.marineSystem.addPronyTerm(mIdx, 1, PronyTerm[T](alpha: T(0.9), beta: T(1.6), c: T(1400), s: T(300)))
  w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(30), seabedEnabled = true, useMarineEnv = true)
  w.setMooringCurrent(vec3(T(0.6), T(0), T(0.15)))
  var lt = defaultMoorLineType[T]()
  lt.diameter = T(0.08); lt.massPerLen = T(35); lt.ea = T(4.0e7); lt.dampingBA = T(-0.05)
  lt.cdNormal = T(1.6); lt.cdAxial = T(0.05); lt.caNormal = T(1); lt.caAxial = T(0)
  lt.seabedMuAxial = T(0.2); lt.seabedMuTransverse = T(0.5)
  for d in [vec3(T(1), T(0), T(0)), vec3(T(-1), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(-1))]:
    discard w.addMooringLine(lt, 24, T(65),
      moorFixed(vec3(d.x * T(52), T(-29.96), d.z * T(52))), moorBody(buoy, vec3(d.x * T(1.6), T(-0.5), d.z * T(1.6))))
  var rod = initStraightRod[T](16, T(1), T(0.02), T(1200), T(5.0e6), T(0.35), iterations = 24, damping = T(1.5))
  rod.clampNode(0)
  discard w.addCosseratRod(rod)
  w

template poisonCase(T: typedesc; name: string; expectSame: bool; body: untyped) =
  block:
    var a = build[T]()
    let dt = T(1) / T(60)
    for _ in 0 ..< 60: a.step(dt)
    var b {.inject.} = a
    body
    for _ in 0 ..< 120:
      a.step(dt); b.step(dt)
    let same = worldStateHash(a) == worldStateHash(b)
    let verdict = if same: "DERIVED (hash identical)" else: "STATE (hash diverged)"
    let okMark = if same == expectSame: "as-expected" else: "SURPRISE"
    echo "  [" & $T & "] " & alignLeft(name, 46) & " -> " & verdict & " [" & okMark & "]"

proc run(T: typedesc) =
  let nanT = T(NaN)
  # ---- positive controls (must diverge) ----
  poisonCase(T, "CONTROL mooring vel[k] += 1e-3", false):
    for ln in b.mooringSystem.lines.mitems:
      for k in 0 .. ln.nSegments: ln.vel[k].x += T(1e-3)
  poisonCase(T, "CONTROL marine pronyStates zr += 1", false):
    for mb in b.marineSystem.bodies.mitems:
      for d in 0 ..< 6: mb.pronyStates[d].zr[0] += T(1)
  poisonCase(T, "CONTROL rod vel += 1e-3", false):
    for r in b.cosseratRods.mitems:
      for k in 0 ..< r.core.vel.len: r.core.vel[k].x += T(1e-3)
  # ---- candidate derived fields ----
  poisonCase(T, "mooring tangent = NaN", true):
    for ln in b.mooringSystem.lines.mitems:
      for k in 0 .. ln.nSegments: ln.tangent[k] = moorVec3(nanT, nanT, nanT)
  poisonCase(T, "mooring prevPos = NaN", true):
    for ln in b.mooringSystem.lines.mitems:
      for k in 0 .. ln.nSegments: ln.prevPos[k] = moorVec3(nanT, nanT, nanT)
  poisonCase(T, "mooring invMPar/invMPerp = NaN", true):
    for ln in b.mooringSystem.lines.mitems:
      for k in 0 .. ln.nSegments: (ln.invMPar[k] = nanT; ln.invMPerp[k] = nanT)
  poisonCase(T, "mooring fluidU/DuDt/Eta = NaN", true):
    for ln in b.mooringSystem.lines.mitems:
      for k in 0 .. ln.nSegments:
        ln.fluidU[k] = moorVec3(nanT, nanT, nanT); ln.fluidDuDt[k] = moorVec3(nanT, nanT, nanT); ln.fluidEta[k] = nanT
  poisonCase(T, "mooring tensionLambda/lambdaEndA/B = NaN", true):
    for ln in b.mooringSystem.lines.mitems:
      for e in 0 ..< ln.nSegments: ln.tensionLambda[e] = nanT
      ln.lambdaEndA = moorVec3(nanT, nanT, nanT); ln.lambdaEndB = moorVec3(nanT, nanT, nanT)
  poisonCase(T, "mooring endA/endB.tension = NaN", true):
    for ln in b.mooringSystem.lines.mitems:
      ln.endA.tension = moorVec3(nanT, nanT, nanT); ln.endB.tension = moorVec3(nanT, nanT, nanT)
  poisonCase(T, "mooring body-end endB.target = NaN", true):
    for ln in b.mooringSystem.lines.mitems: ln.endB.target = moorVec3(nanT, nanT, nanT)
  poisonCase(T, "mooring compressiveCount = 12345", true):
    for ln in b.mooringSystem.lines.mitems: ln.compressiveCount = 12345
  poisonCase(T, "mooring lastSampleTime = NaN", true):
    b.mooringSystem.lastSampleTime = nanT
  poisonCase(T, "mooring substepCount = 999", true):
    b.mooringSystem.substepCount = 999
  poisonCase(T, "mooring endA/B.bodyIndex = -7", true):
    for ln in b.mooringSystem.lines.mitems: (ln.endA.bodyIndex = -7; ln.endB.bodyIndex = -7)
  poisonCase(T, "marine scratch = default", true):
    b.marineSystem.scratch = default(typeof(b.marineSystem.scratch))
  poisonCase(T, "marine last* telemetry = NaN", true):
    for mb in b.marineSystem.bodies.mitems:
      mb.lastSubmergedVol = nanT
      mb.lastBuoyancyForce = vec3(nanT, nanT, nanT)
      mb.lastHydroTorque = vec3(nanT, nanT, nanT)
      mb.lastRadiationForce = vec3(nanT, nanT, nanT)
  poisonCase(T, "rod prevPos/prevRot = NaN", true):
    for r in b.cosseratRods.mitems:
      for k in 0 ..< r.core.prevPos.len: r.core.prevPos[k] = rodVec3(nanT, nanT, nanT)
      for k in 0 ..< r.core.prevRot.len: r.core.prevRot[k].x = nanT
  poisonCase(T, "rod lambdaV/lambdaU = NaN", true):
    for r in b.cosseratRods.mitems:
      for k in 0 ..< r.core.lambdaV.len: r.core.lambdaV[k] = rodVec3(nanT, nanT, nanT)
      for k in 0 ..< r.core.lambdaU.len: r.core.lambdaU[k] = rodVec3(nanT, nanT, nanT)
  poisonCase(T, "rod angVel += 1e-3 (control-ish)", false):
    for r in b.cosseratRods.mitems:
      for k in 0 ..< r.core.angVel.len: r.core.angVel[k].x += T(1e-3)

when defined(withProny): echo "(-d:withProny: heave Prony radiation term attached)"
echo "Slice 57 snapshot field probe (60 steps, poison, +120 steps, worldStateHash compare)"
run(float64)
run(float32)
