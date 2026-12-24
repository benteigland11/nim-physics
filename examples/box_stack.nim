## Example 2: 10-Box Vertical Stack — Sleeping, Zero Spurious Events & Top-Down Raycast
import std/[strformat]
import nim_physics

proc main() =
  var cfg = defaultSolverConfig[float64]()
  cfg.enableSleeping = true
  var w = initWorld[float64](cfg = cfg)

  discard w.createStaticBox(vec3(20.0, 0.5, 20.0), vec3(0.0, -0.5, 0.0))

  var boxes: seq[BodyHandle] = @[]
  for i in 0 ..< 10:
    boxes.add(w.createBoxBody(
      vec3(0.5, 0.5, 0.5),
      vec3(0.0, 0.5 + float64(i) * 1.0, 0.0),
      mass = 1.0,
      friction = 0.6,
    ))

  let dt = 1.0 / 60.0
  var allAsleep = false
  var spuriousPostSleep = 0
  for _ in 0 ..< 300:
    w.step(dt)
    var sleepingNow = 0
    for bh in boxes:
      if w.isBodySleeping(bh):
        inc sleepingNow
    if allAsleep:
      spuriousPostSleep += w.contactEvents.beginEvents.len + w.contactEvents.endEvents.len
    if sleepingNow == boxes.len:
      allAsleep = true

  var sleepingCount = 0
  for bh in boxes:
    if w.isBodySleeping(bh):
      inc sleepingCount

  let topY = w.bodyPos(boxes[^1]).y
  let hit = w.raycast(vec3(0.0, 15.0, 0.0), vec3(0.0, -1.0, 0.0), 20.0)
  let rayHitTop = hit.hit and hit.body == boxes[^1]

  doAssert topY > 9.35, "Stack sagged too far: topY=" & $topY
  doAssert sleepingCount == 10, "Expected all 10 boxes sleeping, got " & $sleepingCount
  doAssert w.activeContacts.len >= 10, "Expected >= 10 active contacts, got " & $w.activeContacts.len
  doAssert spuriousPostSleep == 0, "Expected 0 spurious post-sleep events, got " & $spuriousPostSleep
  doAssert rayHitTop, "Top-down raycast did not hit top box"

  echo fmt"[box_stack] PASS: topY={topY:.4f} m, sleeping={sleepingCount}/10, activeContacts={w.activeContacts.len}, spuriousPostSleep={spuriousPostSleep}, rayHitTop={rayHitTop}"

main()
