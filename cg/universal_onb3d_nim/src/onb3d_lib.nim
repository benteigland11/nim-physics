## Duff et al. (2017) branchless 3D orthonormal basis construction and
## tangent-plane impulse/vector re-projection parameterized over `T: SomeFloat`.
##
## Reference: Duff, T. et al. (2017). "Building an Orthonormal Basis, Revisited." JCGT 6(1).

type
  OnbVec3*[T: SomeFloat] = object
    x*, y*, z*: T

func onbVec3*[T: SomeFloat](x, y, z: T): OnbVec3[T] {.inline.} =
  OnbVec3[T](x: x, y: y, z: z)

func dot*[T: SomeFloat](a, b: OnbVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*[T: SomeFloat](a, b: OnbVec3[T]): OnbVec3[T] {.inline.} =
  OnbVec3[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )

func duffOnb*[T: SomeFloat](n: OnbVec3[T]): tuple[t1, t2: OnbVec3[T]] {.inline.} =
  ## Constructs a right-handed orthonormal basis `(t1, t2)` orthogonal to unit vector `n`.
  ## Singularity-free across the entire unit sphere, including `(0, 0, -1)`.
  let s = if n.z < T(0): T(-1) else: T(1)
  let a = T(-1) / (s + n.z)
  let b = n.x * n.y * a
  let t1 = OnbVec3[T](x: T(1) + s * n.x * n.x * a, y: s * b, z: -s * n.x)
  let t2 = OnbVec3[T](x: b, y: s + n.y * n.y * a, z: -n.y)
  (t1, t2)

func reprojectTangent*[T: SomeFloat](
  oldNormal, newNormal: OnbVec3[T];
  c1Old, c2Old: T;
): tuple[c1, c2: T] {.inline.} =
  ## Re-projects tangent-plane coordinates `(c1Old, c2Old)` expressed in `duffOnb(oldNormal)`
  ## onto `duffOnb(newNormal)`.
  let (t1Old, t2Old) = duffOnb(oldNormal)
  let (t1New, t2New) = duffOnb(newNormal)
  let w = OnbVec3[T](
    x: t1Old.x * c1Old + t2Old.x * c2Old,
    y: t1Old.y * c1Old + t2Old.y * c2Old,
    z: t1Old.z * c1Old + t2Old.z * c2Old,
  )
  (dot(w, t1New), dot(w, t2New))
