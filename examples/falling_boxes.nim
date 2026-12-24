## Example 1: Falling Boxes — Handle API, Contact/Hit Events & Overlap Queries
import std/[strformat]
import nim_physics

proc main() =
  var w = initWorld[float64]()
  let floorH = w.createStaticBox(vec3(20.0, 0.5, 20.0), vec3(0.0, -0.5, 0.0))

  var boxes: seq[BodyHandle] = @[]
  for i in 0 ..< 5:
    let x = float64(i - 2) * 1.6
    let y = 2.0 + float64(i) * 0.6
    boxes.add(w.createBoxBody(vec3(0.5, 0.5, 0.5), vec3(x, y, 0.0), mass = 1.0, userData = uint64(i + 1)))

  var totalBegins = 0
  var totalHits = 0
  let dt = 1.0 / 60.0
  for stepIdx in 0 ..< 180:
    w.step(dt)
    for ev in w.contactEvents.beginEvents:
      inc totalBegins
      echo fmt"  step {stepIdx:3d}: Begin ({ev.bodyA.index}, {ev.bodyB.index}) n=({ev.normal.x:.2f},{ev.normal.y:.2f},{ev.normal.z:.2f})"
    for he in w.contactEvents.hitEvents:
      inc totalHits
      echo fmt"  step {stepIdx:3d}: Hit   ({he.bodyA.index}, {he.bodyB.index}) v_approach={he.approachSpeed:.3f} m/s imp={he.totalNormalImpulse:.3f}"

  var minY = 1e9
  var maxY = -1e9
  var maxSpd = 0.0
  for bh in boxes:
    let p = w.bodyPos(bh)
    let spd = length(w.bodyLinVel(bh))
    if p.y < minY: minY = p.y
    if p.y > maxY: maxY = p.y
    if spd > maxSpd: maxSpd = spd
    doAssert p.y >= 0.48 and p.y <= 0.52, "Box resting y out of range: " & $p.y

  doAssert maxSpd < 0.05, "Boxes did not settle: maxSpd=" & $maxSpd
  doAssert totalBegins == 5, "Expected 5 Begin events, got " & $totalBegins
  doAssert totalHits >= 5, "Expected >= 5 Hit events, got " & $totalHits

  var fNoFloor = defaultQueryFilter()
  fNoFloor.ignoreBody = floorH
  let aabbHits = w.overlapAabb(aabb(vec3(-5.0, 0.0, -1.0), vec3(5.0, 2.0, 1.0)), fNoFloor)
  doAssert aabbHits.len == 5, "Expected 5 dynamic boxes in overlapAabb, got " & $aabbHits.len

  let centerHits = w.overlapPoint(vec3(0.0, 0.5, 0.0))
  doAssert centerHits.len == 1 and centerHits[0].body == boxes[2], "Expected center box hit"

  echo fmt"[falling_boxes] PASS: y=[{minY:.4f}, {maxY:.4f}] m, maxSpd={maxSpd:.6f} m/s, begins={totalBegins}, hits={totalHits}, overlapAabb={aabbHits.len}"

main()
