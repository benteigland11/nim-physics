## Layer 2 Queries/CCD & Layer 3 Dynamics Numerical Invariant Test Suite.
## Parameterized over both `float32` and `float64`.
## Covers DYN-1..DYN-10, Q-1..Q-3, and J-1..J-3 (Note 015 §4).

import std/[unittest, math, random, algorithm, strformat, strutils]
import nim_physics

proc runDynamicsSuite[T: SomeFloat](label: string) =
  suite "Dynamics, Solver, Queries & Joints (" & label & ")":

    test "DYN-1: Generational arena stale handles, FIFO reuse & swap-remove":
      var arena = initBodyArena[T](16)
      var rng = initRand(42)
      var live: seq[tuple[h: BodyHandle, tag: uint64]] = @[]
      var dead: seq[BodyHandle] = @[]

      # Check FIFO slot reuse
      let h0 = arena.createBody(defaultBodyDef(sphereShape(T(0.5)), btDynamic, zeroVec3[T]()))
      let h1 = arena.createBody(defaultBodyDef(sphereShape(T(0.5)), btDynamic, zeroVec3[T]()))
      check arena.destroyBody(h0)
      check not arena.isAlive(h0)
      check not arena.destroyBody(h0)
      let h2 = arena.createBody(defaultBodyDef(sphereShape(T(0.5)), btDynamic, zeroVec3[T]()))
      check h2.index == h0.index
      check h2.gen == h0.gen + 1'u32
      check arena.isAlive(h1)
      check arena.isAlive(h2)
      check arena.destroyBody(h1)
      check arena.destroyBody(h2)

      # 1,000 random create/destroy ops verifying all surviving handle->userData mappings
      var nextTag = 1'u64
      for step in 0 ..< 1000:
        if live.len == 0 or (live.len < 64 and rng.rand(1.0) < 0.58):
          var def = defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic,
                                   vec3(T(step), T(0), T(0)))
          def.userData = nextTag
          let h = arena.createBody(def)
          live.add((h, nextTag))
          inc nextTag
        else:
          let pick = rng.rand(live.len - 1)
          let removed = live[pick]
          live.del(pick)
          check arena.destroyBody(removed.h)
          dead.add(removed.h)

        check arena.len == live.len
        for item in live:
          check arena.isAlive(item.h)
          check arena.getMeta(item.h).userData == item.tag
        for k in 0 ..< min(dead.len, 16):
          check not arena.isAlive(dead[^(k + 1)])

    test "DYN-2: Canonical islands & greedy bitmask graph coloring (GC-1..GC-3)":
      let edgesA = @[(4'i32, 5'i32), (1'i32, 2'i32), (5'i32, 6'i32), (0'i32, 2'i32)]
      let edgesB = @[(0'i32, 2'i32), (5'i32, 6'i32), (4'i32, 5'i32), (1'i32, 2'i32)]
      let islA = buildIslands(8, edgesA)
      let islB = buildIslands(8, edgesB)
      check islA.islandCount == islB.islandCount
      check islA.islandOf == islB.islandOf
      check islA.islandOf[0] == 0
      check islA.islandOf[1] == 0
      check islA.islandOf[2] == 0
      check islA.islandOf[3] == 1
      check islA.islandOf[4] == 2
      check islA.islandOf[5] == 2
      check islA.islandOf[6] == 2
      check islA.islandOf[7] == 3

      # Graph coloring: 100 dynamic bodies with grid + random + static contacts
      var cEdges: seq[tuple[a, b: int32]] = @[]
      for i in 0'i32 ..< 99'i32:
        cEdges.add((i, i + 1))
      for i in 0'i32 ..< 50'i32:
        cEdges.add((i, i + 50))
      for i in 0'i32 ..< 30'i32:
        cEdges.add((i, -1'i32)) # dynamic-static contact
      let gc = colorConstraints(100, cEdges, numColors = 24, staticColorStart = 20)

      # GC-2: partition completeness
      var totalBucketed = 0
      for b in gc.buckets: totalBucketed += b.len
      check totalBucketed == cEdges.len

      # GC-1: zero write conflicts per non-overflow color
      for c in 0 ..< gc.overflowColor:
        var seen = newSeq[bool](100)
        for ei in gc.buckets[c]:
          let (a, b) = cEdges[ei]
          if a >= 0:
            check not seen[a]
            seen[a] = true
          if b >= 0:
            check not seen[b]
            seen[b] = true

      # GC-3: static-last priority (dynamic-static edges land in [20, 23))
      var staticInStaticRange = 0
      for ei in 0 ..< cEdges.len:
        if cEdges[ei].b < 0 and gc.colorOf[ei] >= 20 and gc.colorOf[ei] < 23:
          inc staticInStaticRange
      check staticInStaticRange == 30

    test "DYN-3: 10-box 3D resting stack (5 s @ 60 Hz)":
      var w = initWorld[T]()
      discard w.createBody(defaultBodyDef(boxShape(vec3(T(10), T(0.5), T(10))), btStatic, vec3(T(0), T(-0.5), T(0))))
      var handles: seq[BodyHandle] = @[]
      for i in 0 ..< 10:
        let y = T(0.5) + T(i) * T(1.0)
        handles.add(w.createBody(defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic, vec3(T(0), y, T(0)), mass = T(1))))

      let dt = T(1.0 / 60.0)
      for _ in 0 ..< 300:
        w.step(dt)

      var maxYErr = T(0)
      var finalKE = T(0)
      for i in 0 ..< 10:
        let expectedY = T(0.5) + T(i) * T(1.0)
        let sim = w.arena.getSim(handles[i])
        let st = w.arena.getState(handles[i])
        maxYErr = max(maxYErr, abs(sim.pos.y - expectedY))
        finalKE = finalKE + T(0.5) * lengthSq(st.linVel)
      let topPos = w.arena.getSim(handles[^1]).pos
      let topDriftXZ = sqrt(topPos.x * topPos.x + topPos.z * topPos.z)
      echo &"  [{label}] DYN-3 10-box: maxYErr={float(maxYErr):.3e} topDriftXZ={float(topDriftXZ):.3e} KE={float(finalKE):.3e}"
      check maxYErr < T(0.05)
      check topDriftXZ < T(0.05)
      when sizeof(T) == 4:
        check finalKE < T(5e-3)
      else:
        check finalKE < T(1e-3)

    test "DYN-4: 100:1 heavy-on-light 3D stack (3 s @ 60 Hz)":
      var cfg = defaultSolverConfig[T]()
      cfg.contactHertz = T(60.0)
      var w = initWorld[T](cfg)
      discard w.createBody(defaultBodyDef(boxShape(vec3(T(10), T(0.5), T(10))), btStatic, vec3(T(0), T(-0.5), T(0))))
      let hLight = w.createBody(defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(1)))
      let hHeavy = w.createBody(defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic, vec3(T(0), T(1.5), T(0)), mass = T(100)))

      let dt = T(1.0 / 60.0)
      for _ in 0 ..< 180:
        w.step(dt)

      let lightYErr = abs(w.arena.getSim(hLight).pos.y - T(0.5))
      let heavyYErr = abs(w.arena.getSim(hHeavy).pos.y - T(1.5))
      echo &"  [{label}] DYN-4 100:1: lightYErr={float(lightYErr):.3e} heavyYErr={float(heavyYErr):.3e}"
      check lightYErr < T(0.02)
      check heavyYErr < T(0.03)

    test "DYN-5: Restitution e^2 bounce height (h0 = 5 m)":
      let dt = T(1.0 / 60.0)
      let g = T(9.81)
      let h0 = T(5.0)
      let r = T(0.5)
      for eVal in [T(0.0), T(0.5), T(0.8), T(1.0)]:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0), -g, T(0))
        cfg.speculativeMargin = T(0.0)
        var w = initWorld[T](cfg)
        var floorDef = defaultBodyDef(boxShape(vec3(T(10), T(0.5), T(10))), btStatic, vec3(T(0), T(-0.5), T(0)))
        floorDef.restitution = T(0.0)
        discard w.createBody(floorDef)

        var ballDef = defaultBodyDef(sphereShape(r), btDynamic, vec3(T(0), r + h0, T(0)), mass = T(1))
        ballDef.restitution = eVal
        let hBall = w.createBody(ballDef)

        var hitFloor = false
        var peakH = T(0)
        for _ in 0 ..< 240:
          w.step(dt)
          let y = w.arena.getSim(hBall).pos.y - r
          let vy = w.arena.getState(hBall).linVel.y
          if not hitFloor and vy >= T(0):
            hitFloor = true
          if hitFloor:
            if y > peakH: peakH = y
            if vy < T(0) and peakH > T(0.01):
              break

        let expected = eVal * eVal * h0
        echo &"  [{label}] DYN-5 e={float(eVal):.1f}: peakH={float(peakH):.4f} expected={float(expected):.4f}"
        if eVal == T(0):
          check peakH < T(1e-3)
        elif eVal == T(1):
          check abs(peakH - expected) < T(0.02)
        else:
          check abs(peakH - expected) < T(0.08)

    test "DYN-6: Isotropic 2D Coulomb disk friction (0, 22.5, 45 deg)":
      let dt = T(1.0 / 60.0)
      let mu = T(0.4)
      let v0 = T(5.0)
      var dists: array[3, T]
      var maxAngErrDeg = T(0)
      let angles = [T(0.0), T(PI / 8.0), T(PI / 4.0)]

      for ai in 0 ..< 3:
        var cfg = defaultSolverConfig[T]()
        cfg.substeps = 4
        cfg.velocityIterations = 2
        var w = initWorld[T](cfg)
        var floorDef = defaultBodyDef(boxShape(vec3(T(50), T(0.5), T(50))), btStatic, vec3(T(0), T(-0.5), T(0)))
        floorDef.friction = mu
        discard w.createBody(floorDef)

        # Single contact point sphere with locked rotation (pure sliding)
        var spDef = defaultBodyDef(sphereShape(T(0.5)), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(1))
        spDef.friction = mu
        let dir = vec3(cos(angles[ai]), T(0), sin(angles[ai]))
        spDef.linVel = dir * v0
        let hSp = w.createBody(spDef)
        # Lock angular inertia so it slides purely without rolling
        w.arena.getSim(hSp).invInertiaBody = zeroVec3[T]()
        w.arena.getSim(hSp).invInertiaWorld = zeroMat3[T]()

        for _ in 0 ..< 150:
          w.step(dt)

        let p = w.arena.getSim(hSp).pos
        dists[ai] = sqrt(p.x * p.x + p.z * p.z)
        let angActual = arctan2(p.z, p.x)
        let errDeg = abs(angActual - angles[ai]) * T(180.0 / PI)
        if errDeg > maxAngErrDeg: maxAngErrDeg = errDeg

      let meanD = (dists[0] + dists[1] + dists[2]) / T(3)
      let spreadPct = (max(dists[0], max(dists[1], dists[2])) - min(dists[0], min(dists[1], dists[2]))) / meanD * T(100)
      echo &"  [{label}] DYN-6 isotropic friction: spread={float(spreadPct):.6f}% maxAngErr={float(maxAngErrDeg):.6f} deg"
      check spreadPct < T(0.01)
      check maxAngErrDeg < T(0.01)

    test "DYN-7: Free-space 3D off-center collision linear momentum conservation":
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      var w = initWorld[T](cfg)

      var dA = defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic, vec3(T(-1.1), T(0), T(0)), mass = T(2))
      dA.linVel = vec3(T(3.0), T(0), T(0))
      dA.restitution = T(0.8)
      var dB = defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic, vec3(T(1.1), T(0.35), T(0.2)), mass = T(3))
      dB.linVel = vec3(T(-2.0), T(0.5), T(-0.25))
      dB.restitution = T(0.8)

      let hA = w.createBody(dA)
      let hB = w.createBody(dB)
      let p0 = dA.linVel * T(2) + dB.linVel * T(3)

      let dt = T(1.0 / 60.0)
      for _ in 0 ..< 60:
        w.step(dt)

      let p1 = w.arena.getState(hA).linVel * T(2) + w.arena.getState(hB).linVel * T(3)
      let dp = length(p1 - p0)
      echo &"  [{label}] DYN-7 free-space |ΔP|={float(dp):.3e}"
      when sizeof(T) == 4:
        check dp < T(1e-5)
      else:
        check dp < T(1e-13)

    test "DYN-8: 5-box stack sleeping & immediate island waking":
      var cfg = defaultSolverConfig[T]()
      cfg.enableSleeping = true
      var w = initWorld[T](cfg)
      discard w.createBody(defaultBodyDef(boxShape(vec3(T(10), T(0.5), T(10))), btStatic, vec3(T(0), T(-0.5), T(0))))
      var handles: seq[BodyHandle] = @[]
      for i in 0 ..< 5:
        handles.add(w.createBody(defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic,
                                                vec3(T(0), T(0.5) + T(i), T(0)), mass = T(1))))

      let dt = T(1.0 / 60.0)
      var sleptStep = -1
      for step in 1 .. 90:
        w.step(dt)
        var allAsleep = true
        for h in handles:
          if not w.arena.isSleeping(int(w.arena.denseIndex(h))):
            allAsleep = false
            break
        if allAsleep:
          sleptStep = step
          break

      echo &"  [{label}] DYN-8 5-box slept at step {sleptStep} ({float(sleptStep)/60.0:.2f} s)"
      check sleptStep > 0 and sleptStep <= 90

      # Apply impulse to top box -> wakes entire island immediately
      w.applyImpulse(handles[^1], vec3(T(5.0), T(0), T(0)))
      for h in handles:
        check not w.arena.isSleeping(int(w.arena.denseIndex(h)))

    test "DYN-9: Speculative anti-tunneling & opt-in Linear-Cast CCD (60 m/s vs 0.1 m wall)":
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.speculativeMargin = T(0.02)
      var w = initWorld[T](cfg)
      discard w.createBody(defaultBodyDef(boxShape(vec3(T(0.05), T(5), T(5))), btStatic, vec3(T(1.0), T(0), T(0))))
      var spDef = defaultBodyDef(sphereShape(T(0.25)), btDynamic, vec3(T(0.0), T(0), T(0)), mass = T(1))
      spDef.linVel = vec3(T(60.0), T(0), T(0))
      spDef.ccdEnabled = true
      let hSp = w.createBody(spDef)

      let dt = T(1.0 / 60.0)
      for _ in 0 ..< 10:
        w.step(dt)

      let finalX = w.arena.getSim(hSp).pos.x
      echo &"  [{label}] DYN-9 60 m/s vs thin wall: finalX={float(finalX):.4f} (expected ~0.7000)"
      check finalX < T(0.95)
      check abs(finalX - T(0.70)) < T(0.01)

    test "DYN-10: Bitwise determinism across repeated runs":
      proc runDet(): uint64 =
        var w = initWorld[T]()
        discard w.createBody(defaultBodyDef(boxShape(vec3(T(10), T(0.5), T(10))), btStatic, vec3(T(0), T(-0.5), T(0))))
        for i in 0 ..< 6:
          var d = defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic,
                                 vec3(T(0.02 * float(i)), T(0.5) + T(i), T(0)), mass = T(1))
          d.restitution = T(0.2)
          discard w.createBody(d)
        let dt = T(1.0 / 60.0)
        for _ in 0 ..< 120:
          w.step(dt)
        w.worldStateHash()

      let h1 = runDet()
      let h2 = runDet()
      echo &"  [{label}] DYN-10 hash=0x{h1.toHex(16)}"
      check h1 == h2

    test "Q-1..Q-3: Watertight ray-AABB, BVH vs brute-force, GJK-Raycast TOI":
      # Q-1: 10,000 shared-edge seam rays between two touching unit AABBs [0,1]^3 and [1,2]x[0,1]^2
      let b1 = Aabb[T](min: vec3(T(0), T(0), T(0)), max: vec3(T(1), T(1), T(1)))
      let b2 = Aabb[T](min: vec3(T(1), T(0), T(0)), max: vec3(T(2), T(1), T(1)))
      var rng = initRand(1337)
      var seamMisses = 0
      for _ in 0 ..< 10000:
        let oy = T(rng.rand(0.01 .. 0.99))
        let oz = T(rng.rand(0.01 .. 0.99))
        let ox = T(rng.rand(-3.0 .. -0.2))
        let target = vec3(T(1.0), oy, oz)
        let origin = vec3(ox, T(rng.rand(-1.0 .. 2.0)), T(rng.rand(-1.0 .. 2.0)))
        let dir = (target - origin) * T(2.0)
        let h1 = rayAabb(origin, dir, b1, T(1))
        let h2 = rayAabb(origin, dir, b2, T(1))
        if not h1.hit and not h2.hit:
          inc seamMisses
      # Also test axis-aligned face ray with dir.x == 0 on boundary x == 0
      let faceHit = rayAabb(vec3(T(0), T(-1), T(0.5)), vec3(T(0), T(4), T(0)), b1, T(1))
      check faceHit.hit
      check seamMisses == 0

      # Q-2: 1,000 random rays against 100 spheres in DynamicBvh vs brute-force
      var tree = initDynamicBvh[T](128)
      var centers: seq[Vec3[T]] = @[]
      var radii: seq[T] = @[]
      for i in 0 ..< 100:
        let c = vec3(T(rng.rand(-10.0 .. 10.0)), T(rng.rand(-10.0 .. 10.0)), T(rng.rand(-10.0 .. 10.0)))
        let r = T(rng.rand(0.2 .. 1.0))
        centers.add(c)
        radii.add(r)
        discard tree.insert(int32(i), Aabb[T](min: c - vec3(r, r, r), max: c + vec3(r, r, r)))

      var mismatches = 0
      for _ in 0 ..< 1000:
        let o = vec3(T(rng.rand(-15.0 .. 15.0)), T(rng.rand(-15.0 .. 15.0)), T(rng.rand(-15.0 .. 15.0)))
        let d = vec3(T(rng.rand(-20.0 .. 20.0)), T(rng.rand(-20.0 .. 20.0)), T(rng.rand(-20.0 .. 20.0)))
        var bfId = -1'i32
        var bfT = T(2)
        for i in 0 ..< 100:
          let h = raycastSphere(o, d, centers[i], radii[i], T(1))
          if h.hit and h.fraction < bfT:
            bfT = h.fraction
            bfId = int32(i)

        var bvhId = -1'i32
        var bvhT = T(2)
        tree.raycast(o, d, T(1), proc(uid: int32; curMax: T): T =
          let h = raycastSphere(o, d, centers[uid], radii[uid], curMax)
          if h.hit and h.fraction < bvhT:
            bvhT = h.fraction
            bvhId = uid
            return h.fraction
          curMax
        )
        if bvhId != bfId or (bfId >= 0 and abs(bvhT - bfT) > T(1e-5)):
          inc mismatches
      check mismatches == 0

      # Q-3: GJK-Raycast TOI accuracy on box-box and sphere-sphere
      let boxA = boxShape(vec3(T(0.5), T(0.5), T(0.5)))
      let boxB = boxShape(vec3(T(0.5), T(0.5), T(0.5)))
      let swBox = castShape(
        boxA, transform(identityQuat[T](), vec3(T(0), T(0), T(0))), vec3(T(4), T(0), T(0)),
        boxB, transform(identityQuat[T](), vec3(T(3), T(0), T(0))), zeroVec3[T](),
        distTol = T(1e-4),
      )
      check swBox.hit
      check abs(swBox.fraction - T(0.5)) < T(2e-5)

      let spA = sphereShape(T(0.5))
      let spB = sphereShape(T(0.5))
      let swSp = castShape(
        spA, transform(identityQuat[T](), vec3(T(0), T(0), T(0))), vec3(T(4), T(0), T(0)),
        spB, transform(identityQuat[T](), vec3(T(3), T(0), T(0))), zeroVec3[T](),
        distTol = T(1e-4),
      )
      check swSp.hit
      check abs(swSp.fraction - T(0.5)) < T(2e-5)
      check swSp.iterations == 1

    test "J-1..J-3: Distance pendulum, 50:1 Ball-Socket chain & 5-DOF Hinge motor":
      let dt = T(1.0 / 60.0)

      # J-1: Distance pendulum (L0 = 2.0 m, released horizontally, 3 s)
      block:
        var w = initWorld[T]()
        let anchor = w.createBody(defaultBodyDef(sphereShape(T(0.1)), btStatic, vec3(T(0), T(5), T(0))))
        let bob = w.createBody(defaultBodyDef(sphereShape(T(0.25)), btDynamic, vec3(T(2), T(5), T(0)), mass = T(1)))
        discard w.addJoint(distanceJointDef(anchor, bob, zeroVec3[T](), zeroVec3[T](), T(2.0), hertz = T(60.0)))
        var maxLenErr = T(0)
        for _ in 0 ..< 180:
          w.step(dt)
          let d = length(w.arena.getSim(bob).pos - w.arena.getSim(anchor).pos)
          maxLenErr = max(maxLenErr, abs(d - T(2.0)))
        echo &"  [{label}] J-1 pendulum maxLenErr={float(maxLenErr):.3e} m"
        check maxLenErr < T(2e-3)

      # J-2: 50:1 Ball-Socket 10-link chain (heavy 50 kg bob at bottom, 2 s)
      block:
        var w = initWorld[T]()
        let root = w.createBody(defaultBodyDef(boxShape(vec3(T(0.2), T(0.2), T(0.2))), btStatic, vec3(T(0), T(15), T(0))))
        var prev = root
        var links: seq[BodyHandle] = @[]
        for i in 0 ..< 10:
          let m = if i == 9: T(50.0) else: T(1.0)
          let y = T(15.0) - T(i + 1) * T(1.0) + T(0.5)
          let b = w.createBody(defaultBodyDef(boxShape(vec3(T(0.15), T(0.5), T(0.15))), btDynamic,
                                              vec3(T(0), y, T(0)), mass = m))
          let ancA = if i == 0: zeroVec3[T]() else: vec3(T(0), T(-0.5), T(0))
          discard w.addJoint(ballSocketJointDef(prev, b, ancA, vec3(T(0), T(0.5), T(0)), hertz = T(60.0)))
          links.add(b)
          prev = b
        for _ in 0 ..< 120:
          w.step(dt)
        let tipPos = w.arena.getSim(links[^1]).pos
        let expectedTipY = T(15.0) - T(9.5)
        let drift = abs(tipPos.y - expectedTipY)
        echo &"  [{label}] J-2 50:1 chain tipDrift={float(drift):.3e} m"
        check drift < T(0.25)

      # J-3: 5-DOF Hinge with velocity motor (target = 4.0 rad/s about Z axis)
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        var w = initWorld[T](cfg)
        let stator = w.createBody(defaultBodyDef(boxShape(vec3(T(0.2), T(0.2), T(0.2))), btStatic, vec3(T(0), T(3), T(0))))
        let rotor = w.createBody(defaultBodyDef(boxShape(vec3(T(0.5), T(0.15), T(0.15))), btDynamic, vec3(T(0.5), T(3), T(0)), mass = T(1)))
        let targetOmega = T(4.0)
        discard w.addJoint(hingeJointDef(
          stator, rotor,
          zeroVec3[T](), vec3(T(-0.5), T(0), T(0)),
          vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)),
          hertz = T(60.0),
          enableMotor = true,
          motorSpeed = targetOmega,
          maxMotorTorque = T(100.0),
        ))
        for _ in 0 ..< 120:
          w.step(dt)
        let simR = w.arena.getSim(rotor)
        let stR = w.arena.getState(rotor)
        let anchorWorldR = simR.pos + rotate(simR.rot, vec3(T(-0.5), T(0), T(0)))
        let posErr = length(anchorWorldR - vec3(T(0), T(3), T(0)))
        let axisR = normalize(rotate(simR.rot, vec3(T(0), T(0), T(1))))
        let axisErr = arccos(clamp(dot(axisR, vec3(T(0), T(0), T(1))), T(-1), T(1)))
        let omegaErr = abs(stR.angVel.z - targetOmega)
        echo &"  [{label}] J-3 hinge: posErr={float(posErr):.3e} axisErr={float(axisErr):.3e} omegaErr={float(omegaErr):.3e}"
        check posErr < T(2e-3)
        check axisErr < T(1e-3)
        check omegaErr < T(1e-5)

runDynamicsSuite[float32]("float32")
runDynamicsSuite[float64]("float64")
