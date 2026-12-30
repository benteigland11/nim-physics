## Example: two kinematic compliant box pads squeeze and lift a rigid box (Build Slice 76).
import std/strformat
import nim_physics

proc main() =
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, 0.0, -9.81)
  cfg.enableSleeping = false
  cfg.substeps = 4
  var w = initWorld[float64](cfg = cfg)

  discard w.createStaticBox(vec3(2.0, 2.0, 0.25), vec3(0.0, 0.0, -0.25), friction = 0.8)

  var od = defaultBodyDef[float64](boxShape[float64](vec3(0.1, 0.1, 0.1)), btDynamic, vec3(0.0, 0.0, 0.1))
  od.mass = 0.5
  od.friction = 0.8
  let obj = w.createBody(od)
  w.setHydroelastic(obj, HydroMaterial[float64](rigid: true, friction: 0.8, resolution: 16))

  var pads: array[2, BodyHandle]
  for i in 0 .. 1:
    let side = if i == 0: -1.0 else: 1.0
    var pd = defaultBodyDef[float64](boxShape[float64](vec3(0.04, 0.12, 0.12)), btKinematic,
                                     vec3(side * 0.145, 0.0, 0.1))
    pd.friction = 0.8
    pads[i] = w.createBody(pd)
    w.setHydroelastic(pads[i], HydroMaterial[float64](modulus: 1e5, dissipation: 20.0, friction: 0.8,
                                                     resolution: 16))

  let dt = 1.0 / 120.0
  for step in 1 .. 360:
    # 0.0-0.5 s: close 9 mm on each side (4 mm compression); 0.5-1.0 s: hold;
    # 1.0-2.0 s: lift 0.3 m; 2.0-3.0 s: hold aloft.
    var vx, vz: float64
    if step <= 60: vx = 0.009 / 0.5
    elif step > 120 and step <= 240: vz = 0.3
    discard w.setBodyLinVel(pads[0], vec3(vx, 0.0, vz))
    discard w.setBodyLinVel(pads[1], vec3(-vx, 0.0, vz))
    w.step(dt)
    # Advance the prescribed pad poses; velocities above provide the contact motion during the step.
    for pad in pads:
      discard w.setBodyPos(pad, w.bodyPos(pad) + w.bodyLinVel(pad) * dt)

    if step mod 60 == 0:
      let t = float64(step) * dt
      echo fmt"t={t:.1f} s object z={w.bodyPos(obj).z:.4f} m"
      for i in 0 .. 1:
        var found = false
        for p in w.hydroPatches:
          if (p.bodyA == obj and p.bodyB == pads[i]) or (p.bodyA == pads[i] and p.bodyB == obj):
            found = true
            let name = if i == 0: "left" else: "right"
            echo fmt"  {name} pad: normal force={p.normalForce:.3f} N area={p.area:.5f} m^2 max pressure={p.maxPressure:.1f} Pa"
        if not found:
          let name = if i == 0: "left" else: "right"
          echo fmt"  {name} pad: no contact"

  doAssert w.bodyPos(obj).z > 0.39, "The compliant pads did not lift the rigid box"
  echo "[hydroelastic_grasp] PASS"

main()
