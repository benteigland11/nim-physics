## Reverberant Enclosure Acoustics (Allen-Berkley ISM, Borish Patches, Eyring-Norris RT60,
## Impulse-Invariant DiffuseReverbTank, ISO 3382-1 Schroeder EDC)
## Re-exported from Cartograph widget `universal-reverb-enclosure3d-nim` (v1.0.0) with `Vec3[T]`
## overloads and `RadiativePatch[T]` conversion glue.

import std/math
import ../math/vec3
import ../../../cg/universal_reverb_enclosure3d_nim/src/reverb_enclosure3d_lib
import ../../../cg/universal_view_factor3d_nim/src/view_factor3d_lib

export reverb_enclosure3d_lib

func toReverbVec3*[T: SomeFloat](v: Vec3[T]): ReverbVec3[T] {.inline.} =
  ReverbVec3[T](x: v.x, y: v.y, z: v.z)

func toVec3*[T: SomeFloat](v: ReverbVec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func makeShoeboxEnclosure*[T: SomeFloat](
  bMin, bMax: Vec3[T];
  faces: array[6, AcousticWallMaterial[T]];
): ShoeboxEnclosure[T] {.inline.} =
  ShoeboxEnclosure[T](bMin: toReverbVec3(bMin), bMax: toReverbVec3(bMax), faces: faces)

func makeUniformShoebox*[T: SomeFloat](
  bMin, bMax: Vec3[T];
  mat: AcousticWallMaterial[T];
): ShoeboxEnclosure[T] {.inline.} =
  result.bMin = toReverbVec3(bMin)
  result.bMax = toReverbVec3(bMax)
  for f in 0 ..< 6:
    result.faces[f] = mat

func rayIntersectsQuadPatch*[T: SomeFloat](
  a, b: Vec3[T];
  patch: AcousticWallPatch[T];
  hitT: var float64;
  hitPos: var Vec3[T];
): bool {.inline.} =
  var pHit: ReverbVec3[T]
  result = reverb_enclosure3d_lib.rayIntersectsQuadPatch(
    toReverbVec3(a), toReverbVec3(b), patch, hitT, pHit
  )
  if result:
    hitPos = toVec3(pHit)

func buildShoeboxFoldedPath*[T: SomeFloat](
  srcPos, rcvPos, bMin, bMax: Vec3[T];
  nx, ny, nz: int;
  pts: var array[MaxFoldedWaypoints, Vec3[T]];
): int {.inline.} =
  var rPts: array[MaxFoldedWaypoints, ReverbVec3[T]]
  result = reverb_enclosure3d_lib.buildShoeboxFoldedPath(
    toReverbVec3(srcPos), toReverbVec3(rcvPos),
    toReverbVec3(bMin), toReverbVec3(bMax),
    nx, ny, nz, rPts
  )
  for i in 0 ..< result:
    pts[i] = toVec3(rPts[i])

func toAcousticWallPatch*[T: SomeFloat](
  rp: RadiativePatch[T];
  mat: AcousticWallMaterial[T];
  occluderOnly: bool = false;
): AcousticWallPatch[T] {.inline.} =
  ## Converts a planar RadiativePatch[T] (quad/disc/triangle) into an AcousticWallPatch[T].
  let q = rp.worldXform.rotation
  func rotQ(qv: VfQuat[T]; v: ReverbVec3[T]): ReverbVec3[T] =
    let tx = T(2) * (qv.y * v.z - qv.z * v.y)
    let ty = T(2) * (qv.z * v.x - qv.x * v.z)
    let tz = T(2) * (qv.x * v.y - qv.y * v.x)
    ReverbVec3[T](
      x: v.x + qv.w * tx + (qv.y * tz - qv.z * ty),
      y: v.y + qv.w * ty + (qv.z * tx - qv.x * tz),
      z: v.z + qv.w * tz + (qv.x * ty - qv.y * tx),
    )
  let c = ReverbVec3[T](
    x: rp.worldXform.translation.x,
    y: rp.worldXform.translation.y,
    z: rp.worldXform.translation.z,
  )
  let nrm = rotQ(q, ReverbVec3[T](x: T(0), y: T(0), z: T(1)))
  let tU = rotQ(q, ReverbVec3[T](x: T(1), y: T(0), z: T(0)))
  let tV = rotQ(q, ReverbVec3[T](x: T(0), y: T(1), z: T(0)))
  let hu = if rp.hx > T(0): rp.hx else: max(rp.radius, T(0))
  let hv = if rp.hy > T(0): rp.hy else: max(rp.radius, T(0))
  AcousticWallPatch[T](
    center: c, normal: nrm, tangentU: tU, tangentV: tV,
    halfU: hu, halfV: hv, mat: mat, occluderOnly: occluderOnly,
  )
