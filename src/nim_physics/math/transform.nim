## Rigid 3D transforms (rotation + translation, no scale) parameterized over `T: SomeFloat`.

import ./vec3
import ./quat

type
  Transform*[T: SomeFloat] = object
    rotation*: Quat[T]
    translation*: Vec3[T]

func transform*[T: SomeFloat](rotation: Quat[T]; translation: Vec3[T]): Transform[T] {.inline.} =
  Transform[T](rotation: rotation, translation: translation)

func identityTransform*[T: SomeFloat](): Transform[T] {.inline.} =
  Transform[T](rotation: identityQuat[T](), translation: zeroVec3[T]())

func transformPoint*[T: SomeFloat](t: Transform[T]; p: Vec3[T]): Vec3[T] {.inline.} =
  rotate(t.rotation, p) + t.translation

func transformVector*[T: SomeFloat](t: Transform[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  rotate(t.rotation, v)

func `*`*[T: SomeFloat](a, b: Transform[T]): Transform[T] {.inline.} =
  ## Composition `(a * b)(p) = a(b(p))`.
  Transform[T](
    rotation: normalize(a.rotation * b.rotation),
    translation: rotate(a.rotation, b.translation) + a.translation,
  )

func inverse*[T: SomeFloat](t: Transform[T]): Transform[T] {.inline.} =
  let invR = inverse(t.rotation)
  Transform[T](
    rotation: invR,
    translation: rotate(invR, -t.translation),
  )
