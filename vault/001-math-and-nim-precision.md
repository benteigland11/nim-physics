# 001 — Math Foundations, Nim Precision, and Build Slice 1 Spec

*Cycle 0, Slot 0 — 2026-12-17. Research note + implementation spec for Build Slice 1 (the Slot 3 build wake).*

## 1. Scope

Define the Layer 0 math that every later layer uses: \`Mat3[T]\`, \`Quat[T]\`, \`Transform[T]\`, \`Aabb[T]\`, and inertia-tensor rotation, all generic over \`T: SomeFloat\`. Fix conventions once, and fix the numerical invariant tests that prove the implementation.

## 2. Generic scalar design in Nim 2.x

Facts checked against the Nim 2.4.4 installation on this box and the Nim docs:

- \`SomeFloat = float | float32 | float64\` (Nim \`system\` docs). Plain \`float\` is \`float64\` on this platform (verified: \`float is float64\` prints true). Generic code should therefore be written against \`T\`, and literal suffixes (\`1.0'f32\`) or \`T(x)\` conversions used so an f32 instantiation never silently promotes to f64.
- Machine epsilon, from \`std/fenv.epsilon\` (measured on this box): \`epsilon(float32) = 1.1920929e-7\`, \`epsilon(float64) = 2.220446049250313e-16\`. Note \`epsilon\` is **not** exported by \`std/math\` in 2.4.4 (compile error "undeclared identifier: 'epsilon'" when importing only \`std/math\`); import \`std/fenv\`.
- \`std/math.almostEqual[T: SomeFloat](x, y; unitsInLastPlace = 4)\` does a ULP-scaled comparison and treats infinities correctly (\`NaN\` is never almost-equal to anything). It is a good building block for scalar checks, but invariant tests should still report the **measured** error so regressions are visible.
- \`std/math.classify\` distinguishes \`fcNan\`, \`fcInf\`, \`fcNegInf\`, \`fcSubnormal\`, \`fcZero\`, \`fcNormal\` — useful in tests that assert no NaN/Inf leaked out of normalization.
- \`distinct\` types create incompatible wrappers around a base type. They are useful for *units/IDs* (e.g. \`BodyId = distinct uint32\`) but not for vector types, because a distinct type would not inherit operators cleanly and would add conversion noise. Math types are generic **objects**.

Design rules:

1. **Value types only.** \`type Vec3*[T] = object\` (already the case), never \`ref object\`. Copies are cheap (12 or 24 bytes for Vec3; 36/72 for Mat3; 16/32 for Quat) and ARC/ORC has nothing to count, so hot loops allocate nothing.
2. **\`func\` + \`{.inline.}\`** for all small math operations; \`func\` documents the absence of side effects.
3. **Pass by value** for Vec3/Quat; \`Mat3\` by value is acceptable (≤72 bytes) — revisit only if a benchmark shows copies dominating.
4. **No heap containers inside math types.** AABB lists, manifolds etc. live in the layers above.
5. **Tolerances scale with \`T\`.** Any default epsilon is a multiple of \`epsilon(T)\`, never a hard-coded \`1e-6\`.

### 2.1 Known issue in existing \`Vec3\` to address in Slice 1

- \`normalize\` returns the zero vector for zero input, which is safe but silently hides degenerate input. Keep that behaviour but add \`tryNormalize(v, fallback)\` or a \`normalized\` variant returning whether it succeeded, so collision code can detect degeneracy.
- \`normalize\` computes \`length = sqrt(dot(v, v))\`. For very large components (\`|x| > ~1e19\` in f32, where \`x*x\` overflows to Inf) this yields Inf and a zero result; for very small components it underflows to zero. A scaled normalization (divide by max abs component first) fixes both. Slice 1 should add \`normalizeSafe\` for Quat/Vec3 and test it with extreme magnitudes.
- \`approxEq\` uses an absolute tolerance; fine for O(1) values, wrong for large magnitudes. Add a relative variant or use scaled tolerances in tests.

## 3. Quaternion convention — decision

**Decision: Hamilton algebra, right-handed, stored as \`(x, y, z, w)\` with \`w\` the scalar part.**

Justification:
- **Storage compatibility.** Jolt's \`Quat.h\` documents \`q = [w, v] = [w, x, y, z]\` mathematically but states it stores the quaternion "in a Vec4 as [x, y, z, w]". Bullet's \`btQuaternion\` stores \`w\` at index 3. glam (used by Rapier) constructs with \`from_xyzw\` and \`IDENTITY = (0, 0, 0, 1)\`. glTF stores rotations as \`[x, y, z, w]\`. Vector-first storage means the rotation axis is simply the \`.xyz\` part, as Jolt notes.
- **MuJoCo differs**: its ball-joint identity is \`(1, 0, 0, 0)\`, scalar-first. Any MuJoCo/MJCF import must reorder components; document this at the import boundary, not in the core type.
- **Hamilton, not JPL**: Hamilton multiplication composes active rotations in the same order as matrices (\`R(q1 * q2) = R(q1) R(q2)\`), which is what graphics and game engines expect. The JPL convention used in some aerospace literature reverses the product order; mixing them is a classic source of sign bugs, so the convention is fixed here and tested (test M-Q7 below checks \`rotate(q1 * q2, v) == rotate(q1, rotate(q2, v))\`).

Hamilton product (storage-independent formula):
\`\`\`
(a * b).w = a.w*b.w - a.x*b.x - a.y*b.y - a.z*b.z
(a * b).x = a.w*b.x + a.x*b.w + a.y*b.z - a.z*b.y
(a * b).y = a.w*b.y - a.x*b.z + a.y*b.w + a.z*b.x
(a * b).z = a.w*b.z + a.x*b.y - a.y*b.x + a.z*b.w
\`\`\`

Rotating a vector: \`v' = q * (v, 0) * conj(q)\`. Implement the optimized form \`v' = v + 2w (u × v) + 2 u × (u × v)\` with \`u = (x, y, z)\`, which avoids building temporaries.

Double cover: \`q\` and \`-q\` represent the same rotation. All equality-of-rotation tests must compare up to sign (e.g. \`|dot(q1, q2)|\` close to 1), and interpolation (\`slerp\`, \`nlerp\`) must flip sign when \`dot < 0\`.

## 4. Rotation matrices

- \`Mat3[T]\` stored as three **columns** (column-vector convention), or as \`m[row][col]\` with explicit accessors; whichever is chosen, \`cols[0]\` is the image of the x axis. Column storage makes \`R * v\` and extracting axes natural.
- \`toMat3(q)\` for a unit quaternion:
\`\`\`
| 1-2(y²+z²)   2(xy - wz)   2(xz + wy) |
| 2(xy + wz)   1-2(x²+z²)   2(yz - wx) |
| 2(xz - wy)   2(yz + wx)   1-2(x²+y²) |
\`\`\`
- \`toQuat(R)\` must be **branch-stable**. The naive "compute w from the trace, divide by 4w" loses precision or divides by ~0 when the rotation is near 180°. Shepperd (1978) gives a singularity-free method that selects the largest of \`w, x, y, z\` (equivalently the largest of the four combinations of diagonal entries) and computes the others from it. Slice 1 implements Shepperd's selection. Reference: S. W. Shepperd, "Quaternion from Rotation Matrix", *J. Guidance and Control* 1(3):223–224, 1978. DOI 10.2514/3.55767b.
- Orthonormalization: accumulated products drift from SO(3). Provide \`orthonormalize(R)\` via Gram–Schmidt on columns (recompute the third column as a cross product so det stays +1), and quaternion renormalization \`q / |q|\`.

## 5. Orientation kinematics and angular velocity

Two conventions exist for the frame of \`ω\`:
- **World-frame ω:** \`q̇ = ½ ω_world ⊗ q\` (pure quaternion \`(ω, 0)\` multiplied on the **left**).
- **Body-frame ω:** \`q̇ = ½ q ⊗ ω_body\` (multiplied on the **right**).

MuJoCo documents that free-joint angular velocity is stored in the local body frame. **Decision for nim-physics:** rigid bodies store angular velocity in the **world frame** (common in game engines, makes \`I_world⁻¹ L\` direct), and the integrator API names the frame explicitly (\`integrateWorldOmega\`). Revisit in Slot 1 if body-frame storage proves better for gyroscopic terms.

Exponential-map update (exact for constant ω over the step), using Rodrigues' rotation formula on the quaternion:
\`\`\`
θ = |ω| dt
if θ small:  dq ≈ (½ ω dt, 1)           # avoids division by θ; normalize afterwards
else:        dq = (ω/|ω| · sin(θ/2), cos(θ/2))
q_next = normalize(dq * q)               # world-frame ω
\`\`\`
The small-angle branch threshold should be tied to \`T\`: use the series when \`θ² \` is below roughly \`sqrt(epsilon(T))\`. First-order \`q + ½ dt ω q\` is acceptable for games but changes the norm every step and must be renormalized; the exponential map preserves the norm up to rounding when \`dq\` is built from sin/cos. Slice 1 provides \`quatFromAxisAngle\`, \`quatFromRotationVector\`, and \`integrateWorldOmega\`; Slot 1 studies integrator-level behaviour.

## 6. Inertia tensor transformation

Body-frame inertia \`I_body\` is constant; in world coordinates \`I_world = R I_body R^T\`, and \`I_world⁻¹ = R I_body⁻¹ R^T\`. For principal-axis bodies store the diagonal \`I_body\` (and its inverse) and compute \`I_world⁻¹\` from the rotation each step (or on demand). Polyhedral mass properties can later be computed with Mirtich's algorithm (B. Mirtich, "Fast and Accurate Computation of Polyhedral Mass Properties", *Journal of Graphics Tools* 1(2), 1996. DOI 10.1080/10867651.1996.10487458). Invariants: \`I_world\` stays symmetric, its eigenvalues equal those of \`I_body\` (trace and determinant preserved), and \`I_world\` is positive definite if \`I_body\` is.

## 7. Transforms and AABBs

- \`Transform[T] = object { rotation: Quat[T], translation: Vec3[T] }\` — rigid transform, no scale (scale belongs to shapes). Composition: \`(A ∘ B)(p) = A.rotate(B.rotate(p) + B.t) + A.t\`, i.e. \`rotation = A.q * B.q\`, \`translation = A.rotate(B.t) + A.t\`. Inverse: \`q⁻¹\`, \`-q⁻¹·t\`.
- \`Aabb[T] = object { min, max: Vec3[T] }\`. Operations: \`fromPoints\`, \`merge\`, \`expand(margin)\`, \`overlaps\` (closed boxes), \`contains(point)\`, \`surfaceArea\` (for BVH cost heuristics, as in Catto's dynamic BVH notes), \`transformed(aabb, transform)\`.
- Tight transformed AABB via the absolute-rotation method: \`center' = R c + t\`, \`extent' = |R| e\` (component-wise absolute value of R). This is exact for the rotated box and costs 9 abs + a matrix-vector product. For a quaternion, convert to \`Mat3\` first.
- Broadphase AABBs should be fattened by a margin so small motions don't force updates (standard dynamic-tree practice; Slot 2 decides the policy).

## 8. References

Verified bibliographic records (Crossref, 2026-12-17) unless noted:
- E. Hairer, C. Lubich, G. Wanner. *Geometric Numerical Integration: Structure-Preserving Algorithms for Ordinary Differential Equations*. Springer Series in Computational Mathematics, Springer, 2006. DOI 10.1007/3-540-30666-8.
- H. Yoshida. "Construction of higher order symplectic integrators." *Physics Letters A* 150:262–268, 1990. DOI 10.1016/0375-9601(90)90092-3.
- K. Shoemake. "Animating rotation with quaternion curves." *SIGGRAPH Computer Graphics* 19(3):245–254, 1985. DOI 10.1145/325165.325242. (Quaternion interpolation / slerp.)
- S. W. Shepperd. "Quaternion from Rotation Matrix." *Journal of Guidance and Control* 1(3):223–224, 1978. DOI 10.2514/3.55767b.
- B. Mirtich. "Fast and Accurate Computation of Polyhedral Mass Properties." *Journal of Graphics Tools* 1(2), 1996. DOI 10.1080/10867651.1996.10487458.
- G. van den Bergen. *Collision Detection in Interactive 3D Environments*. CRC Press, 2003. DOI 10.1201/9781482297997. (GJK lineage; for Slot 2.)
- M. Macklin, M. Müller, N. Chentanez. "XPBD: Position-Based Simulation of Compliant Constrained Dynamics." *MIG '16*, pp. 49–54, 2016. DOI 10.1145/2994258.2994272. (For the solver decision.)
- Jolt Physics, \`Docs/Architecture.md\` and \`Jolt/Math/Quat.h\` (github.com/jrouwe/JoltPhysics).
- E. Catto, "Modeling and Solving Constraints", GDC 2009, https://box2d.org/files/ErinCatto_ModelingAndSolvingConstraints_GDC2009.pdf (cited by Jolt); "Dynamic BVH", https://box2d.org/files/ErinCatto_DynamicBVH_Full.pdf.
- Rapier user guide, "Simulation structures", https://rapier.rs/docs/user_guides/python/simulation_structures/ ; Rapier crate list (f64 crates).
- MuJoCo documentation, "Computation" (https://mujoco.readthedocs.io/en/stable/computation/) and "Overview".
- Bullet, \`src/LinearMath/btQuaternion.h\` (github.com/bulletphysics/bullet3).
- glam \`src/f32/scalar/quat.rs\` (github.com/bitshifter/glam-rs).
- Nim docs: \`system\` (\`SomeFloat\`), \`std/math\` (\`almostEqual\`, \`classify\`), \`std/fenv\` (\`epsilon\`), manual ("Distinct type").

## 9. Build Slice 1 — API spec

**Location.** Preferred: \`src/nim_physics/math/{scalar, vec3, mat3, quat, transform, aabb, inertia}.nim\`, with \`src/nim_physics/vec3.nim\` kept as a one-line re-export (\`import nim_physics/math/vec3; export vec3\`) so existing imports keep working. Acceptable fallback: add \`mat3.nim\`, \`quat.nim\`, \`transform.nim\`, \`aabb.nim\`, \`inertia.nim\` next to the existing \`vec3.nim\`. Either way \`src/nim_physics.nim\` exports everything.

\`\`\`nim
# scalar.nim
func eps*[T: SomeFloat](): T {.inline.}          # epsilon(T) from std/fenv
func isFinite*[T: SomeFloat](x: T): bool {.inline.}
func relTol*[T: SomeFloat](k: T): T {.inline.}    # k * epsilon(T)

# mat3.nim  (column-vector convention)
type Mat3*[T: SomeFloat] = object  # columns: array[3, Vec3[T]] or m[3][3]; document choice
func mat3FromColumns*[T](c0, c1, c2: Vec3[T]): Mat3[T]
func identity3*[T](): Mat3[T]
func col*[T](m: Mat3[T]; j: int): Vec3[T]
func \`*\`*[T](m: Mat3[T]; v: Vec3[T]): Vec3[T]
func \`*\`*[T](a, b: Mat3[T]): Mat3[T]
func transpose*[T](m: Mat3[T]): Mat3[T]
func determinant*[T](m: Mat3[T]): T
func inverse*[T](m: Mat3[T]): Mat3[T]            # general inverse; document singular behaviour
func trace*[T](m: Mat3[T]): T
func rotationX*/rotationY*/rotationZ*[T](angle: T): Mat3[T]   # right-handed, positive = CCW about axis
func orthonormalize*[T](m: Mat3[T]): Mat3[T]
func maxAbsDiff*[T](a, b: Mat3[T]): T             # test helper, or in tests only
func frobeniusNorm*[T](m: Mat3[T]): T

# quat.nim  (Hamilton, (x, y, z, w))
type Quat*[T: SomeFloat] = object
  x*, y*, z*, w*: T
func quat*[T](x, y, z, w: T): Quat[T]
func identityQuat*[T](): Quat[T]                  # (0,0,0,1)
func \`*\`*[T](a, b: Quat[T]): Quat[T]             # Hamilton product
func conj*[T](q: Quat[T]): Quat[T]
func dot*[T](a, b: Quat[T]): T
func norm*[T](q: Quat[T]): T
func normalize*[T](q: Quat[T]): Quat[T]           # scaled; identity if zero
func inverse*[T](q: Quat[T]): Quat[T]             # conj / norm²
func rotate*[T](q: Quat[T]; v: Vec3[T]): Vec3[T]
func quatFromAxisAngle*[T](axis: Vec3[T]; angle: T): Quat[T]
func quatFromRotationVector*[T](r: Vec3[T]): Quat[T]   # exp map, r = ω dt
func integrateWorldOmega*[T](q: Quat[T]; omegaWorld: Vec3[T]; dt: T): Quat[T]
func toMat3*[T](q: Quat[T]): Mat3[T]
func toQuat*[T](m: Mat3[T]): Quat[T]             # Shepperd selection
func nlerp*/slerp*[T](a, b: Quat[T]; t: T): Quat[T]   # shortest path (sign flip)

# transform.nim
type Transform*[T: SomeFloat] = object
  rotation*: Quat[T]
  translation*: Vec3[T]
func identityTransform*[T](): Transform[T]
func transformPoint*[T](t: Transform[T]; p: Vec3[T]): Vec3[T]
func transformVector*[T](t: Transform[T]; v: Vec3[T]): Vec3[T]
func \`*\`*[T](a, b: Transform[T]): Transform[T]    # composition a ∘ b
func inverse*[T](t: Transform[T]): Transform[T]

# aabb.nim
type Aabb*[T: SomeFloat] = object
  min*, max*: Vec3[T]
func aabb*[T](mn, mx: Vec3[T]): Aabb[T]
func aabbFromPoints*[T](pts: openArray[Vec3[T]]): Aabb[T]
func merge*[T](a, b: Aabb[T]): Aabb[T]
func expand*[T](a: Aabb[T]; margin: T): Aabb[T]
func overlaps*[T](a, b: Aabb[T]): bool
func contains*[T](a: Aabb[T]; p: Vec3[T]): bool
func contains*[T](a, b: Aabb[T]): bool
func center*/extent*[T](a: Aabb[T]): Vec3[T]
func surfaceArea*[T](a: Aabb[T]): T
func transformed*[T](a: Aabb[T]; t: Transform[T]): Aabb[T]

# inertia.nim
func inertiaWorld*[T](iBody: Mat3[T]; r: Mat3[T]): Mat3[T]      # R I R^T
func inertiaWorldInv*[T](iBodyInv: Mat3[T]; r: Mat3[T]): Mat3[T]
func diagonalInertia*[T](ixx, iyy, izz: T): Mat3[T]
func boxInertia*[T](mass: T; halfExtents: Vec3[T]): Vec3[T]    # m/3 (hy²+hz², ...)
func sphereInertia*[T](mass, radius: T): T                     # 2/5 m r²
\`\`\`

Random inputs for invariant tests: use \`std/random\` with a **fixed seed** per test so failures reproduce; generate unit quaternions by normalizing 4 Gaussian-ish samples (sum of uniforms is fine) and reject near-zero norms.

## 10. Numerical invariant test plan (Build Slice 1)

Notation: \`u32 = epsilon(float32) ≈ 1.192e-7\`, \`u64 = epsilon(float64) ≈ 2.220e-16\`. Tolerances are expressed as multiples of \`u = epsilon(T)\` so one generic test body serves both precisions. The multiples below are **starting budgets** based on operation counts; the build wake must record the **measured maxima** in the vault and tighten budgets to roughly 2–4× measured. A budget may be loosened only with a written explanation of the error source.

Run every test for both \`float32\` and \`float64\` (template like the existing \`runVec3Suite\`). Random suites use ≥ 1,000 samples for single operations and ≥ 10,000 composed rotations for drift tests. Print measured maxima with \`echo\` so they appear in the test log.

| ID | Invariant | Procedure | Proposed bound (max error) |
|---|---|---|---|
| M-V1 | Cross anti-commutativity | random a, b: \`a×b + b×a = 0\` | ≤ 4u · max(1, \|a\|\|b\|) componentwise |
| M-V2 | Jacobi identity | \`a×(b×c) + b×(c×a) + c×(a×b) = 0\` | ≤ 16u · scale |
| M-V3 | Scalar triple product cyclic | \`a·(b×c) = b·(c×a) = c·(a×b)\` | ≤ 8u · scale |
| M-V4 | Lagrange identity | \`\|a×b\|² = \|a\|²\|b\|² − (a·b)²\` | relative ≤ 16u |
| M-V5 | Right-handed basis | \`x×y=z, y×z=x, z×x=y\` | exact |
| M-V6 | Safe normalize at extremes | magnitudes 1e-20 … 1e20 (f32), 1e-200 … 1e200 (f64) | \`\|n\|−1\` ≤ 4u, finite, no NaN |
| M-M1 | Rotation matrices are orthonormal | \`‖RᵀR − I‖_max\` for axis rotations and quat-derived R | ≤ 8u |
| M-M2 | Proper rotation | \`det(R) − 1\` | ≤ 8u |
| M-M3 | Inverse rotation | \`R(θ) R(−θ) = I\`, \`R⁻¹ = Rᵀ\` | ≤ 8u |
| M-M4 | Composition | \`Rz(a)Rz(b) = Rz(a+b)\`; \`(AB)v = A(Bv)\` | ≤ 8u |
| M-M5 | Orthonormalize repairs drift | perturb R by ~1e-3, orthonormalize | M-M1 and M-M2 bounds hold afterwards |
| M-Q1 | Unit norm preserved | random unit q | \`\| \|q\| − 1 \|\` ≤ 2u |
| M-Q2 | Product preserves norm | \`\|q1 q2\|\` for unit inputs | ≤ 4u |
| M-Q3 | Conjugate is inverse | \`q · conj(q) = (0,0,0,1)\` | ≤ 4u |
| M-Q4 | Rotation preserves length and angles | \`\|rotate(q,v)\| = \|v\|\`; \`rotate(q,a)·rotate(q,b) = a·b\` | relative ≤ 16u |
| M-Q5 | quat → mat3 agrees with rotate | \`toMat3(q) v = rotate(q, v)\` | ≤ 16u · scale |
| M-Q6 | Double cover | \`rotate(−q, v) = rotate(q, v)\`; \`toQuat\` may return either sign | equal within ≤ 8u |
| M-Q7 | Hamilton composition order | \`rotate(q1 q2, v) = rotate(q1, rotate(q2, v))\`; \`toMat3(q1 q2) = toMat3(q1) toMat3(q2)\` | ≤ 16u |
| M-Q8 | Round trip quat → mat3 → quat | random q incl. rotations within 1e-3 of 180° about random axes | rotation angle between q and result ≤ 16u (compare via \`\|dot\|\`) |
| M-Q9 | Round trip mat3 → quat → mat3 | same inputs | ≤ 16u max-abs |
| M-Q10 | Axis-angle | \`quatFromAxisAngle(z, π/2)\` rotates x to y | ≤ 8u |
| M-Q11 | Exponential map consistency | \`quatFromRotationVector(ω dt)\` vs axis-angle; small-angle branch continuous across threshold | ≤ 8u; branch mismatch ≤ 8u |
| M-Q12 | Orientation integration drift | 10,000 steps of \`integrateWorldOmega\` with random ω, renormalize each step and also test without | with renorm: \`\| \|q\|−1 \|\` ≤ 4u; report drift without renorm |
| M-Q13 | Interpolation endpoints & unit norm | \`slerp/nlerp(a,b,0)=a\`, \`t=1 → b\`; intermediate unit; shortest path when \`dot(a,b) < 0\` | ≤ 8u |
| M-T1 | Composition associativity | \`(A B) C = A (B C)\` on random transforms, compare transformed sample points | ≤ 32u · scale |
| M-T2 | Inverse | \`A ∘ A⁻¹ = identity\` on sample points | ≤ 32u · scale |
| M-T3 | Identity element | \`A ∘ I = I ∘ A = A\` | ≤ 4u |
| M-A1 | Tight bound from points | \`aabbFromPoints\`: every point inside; each face touched by at least one point | exact |
| M-A2 | Merge invariants | commutative; contains both inputs; minimal (equals componentwise min/max) | exact |
| M-A3 | Transformed AABB contains rotated corners | transform all 8 corners; they lie inside \`transformed\`; each face touched | ≤ 16u · scale |
| M-A4 | Transformed AABB is tight | compare against brute-force min/max of transformed corners | ≤ 16u · scale |
| M-A5 | Overlap symmetry & self | \`overlaps(a,b) = overlaps(b,a)\`; \`overlaps(a,a)\`; touching faces overlap | exact |
| M-A6 | Surface area | unit cube → 6; translation invariant | ≤ 4u |
| M-I1 | Inertia symmetry preserved | \`I_world = R I Rᵀ\` symmetric | ≤ 8u · scale |
| M-I2 | Similarity invariants | \`trace(I_world) = trace(I_body)\`, \`det(I_world) = det(I_body)\` | relative ≤ 16u |
| M-I3 | Rotation equivariance | box rotated 90° about z swaps Ixx and Iyy | ≤ 8u |
| M-I4 | Inverse consistency | \`inertiaWorldInv\` equals inverse of \`inertiaWorld\` | relative ≤ 32u |
| M-D1 | Determinism | run the random suites twice with the same seed | bitwise identical results |

Additional checks:
- Compile the whole math layer and tests with \`--mm:orc\` and \`--mm:arc\` (both should pass; value types should not depend on GC).
- Keep \`tests/test_smoke.nim\` passing unchanged.

## 11. Build-wake checklist

1. Implement §9 API; decide math/ subdirectory vs flat layout and record it.
2. Write \`tests/test_math_invariants.nim\` implementing §10 for f32 and f64, fixed seeds.
3. \`nimble test\`; record measured maxima per invariant in \`vault/\` (e.g. \`vault/002-slice1-results.md\`).
4. Tighten tolerances to measured values; rerun.
5. Update \`ARCHITECTURE.md\` implemented surface, \`INDEX.md\`, \`OPEN_QUESTIONS.md\`; increment \`builds_completed\`.
