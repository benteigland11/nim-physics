## Jolt-Style 3-Point Bounding-Sphere Sleep Detector parameterized over `T: SomeFloat`.
##
## Tracks 3 orthogonal local reference points on each body (the center plus two
## perpendicular offsets at the body's bounding radius) to detect both linear
## translation and angular rotation with zero velocity-threshold jitter.

import ../math/[vec3, quat]

type
  SleepConfig*[T: SomeFloat] = object
    maxMovement*: T
    timeBeforeSleep*: T

  SleepTracker*[T: SomeFloat] = object
    initialized*: bool
    spheres*: array[3, Vec3[T]]
    sleepTime*: T

func defaultSleepConfig*[T: SomeFloat](): SleepConfig[T] {.inline.} =
  SleepConfig[T](
    maxMovement: T(0.03),
    timeBeforeSleep: T(0.5),
  )

func resetSleepTracker*[T: SomeFloat](st: var SleepTracker[T]) {.inline.} =
  st.initialized = false
  st.sleepTime = T(0)

func sampleSleepPoints*[T: SomeFloat](
  pos: Vec3[T];
  rot: Quat[T];
  radius: T = T(0.5);
): array[3, Vec3[T]] {.inline.} =
  [
    pos,
    pos + rotate(rot, vec3(radius, T(0), T(0))),
    pos + rotate(rot, vec3(T(0), radius, T(0))),
  ]

func updateBodySleep*[T: SomeFloat](
  st: var SleepTracker[T];
  pos: Vec3[T];
  rot: Quat[T];
  dt: T;
  cfg: SleepConfig[T];
  radius: T = T(0.5);
): bool =
  ## Advances the 3-point bounding-sphere envelope for a single body.
  ## Returns `true` if the body has remained within `cfg.maxMovement`
  ## for at least `cfg.timeBeforeSleep` seconds.
  let pts = sampleSleepPoints(pos, rot, radius)
  if not st.initialized:
    st.spheres = pts
    st.initialized = true
    st.sleepTime = T(0)
    return false

  let maxMoveSq = cfg.maxMovement * cfg.maxMovement
  var moved = false
  for k in 0 ..< 3:
    if lengthSq(pts[k] - st.spheres[k]) > maxMoveSq:
      moved = true
      break

  if moved:
    st.spheres = pts
    st.sleepTime = T(0)
    return false

  st.sleepTime = st.sleepTime + dt
  st.sleepTime >= cfg.timeBeforeSleep
