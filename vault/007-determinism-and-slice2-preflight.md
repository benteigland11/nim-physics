# 007 — Determinism Architecture & Build Slice 2 Pre-Flight

*Cycle 6 / Slot 2 research note (2026-12-17). Answers Backlog Item 7 (Determinism) and finalizes the Build Slice 2 pre-flight checklist so Cycle 7 (Slot 3) executes cleanly.*

---

## 1. Question & Scope

1. How should `nim-physics` guarantee **bitwise determinism** across repeated runs, build configurations (Debug / Release / Danger / `-march=native`), future multithreaded execution, and eventually cross-platform targets — without sacrificing performance or precision?
2. What exact files, signatures, compiler flags, numerical invariant tests, and Cartograph extractions should **Cycle 7 (Build Slice 2: Integrators, Rotational Dynamics & Determinism)** ship?

---

## 2. Reference Engine Synthesis: Four Flavors of Determinism

### 2.1 Algorithmic Determinism (Box2D v3, Jolt, Rapier)
*Sources: Erin Catto, "Determinism" (`box2d.org/posts/2024/08/determinism/`, Aug 2024); Jorrit Rouwe, Jolt Physics `Docs/Architecture.md` ("Deterministic Simulation"); Dimforge, Rapier Determinism Guide.*

- **Zero internal RNG:** Core library code (`src/`) must never call `std/random`. Randomness belongs only in tests/benchmarks with explicit fixed seeds.
- **Identical API call order:** All three engines (Box2D v3, Jolt, Rapier) require identical creation/removal/mutation order. Recreating a fresh world is required for exact replay if free-list slot reuse would otherwise permute body indices.
- **Canonical ordering:** Broadphase pairs, contact manifolds, constraints, and islands must be ordered canonically by deterministic keys (e.g., `(bodyA.index, bodyB.index, featureId)`), never by pointer address, hash-table bucket order, or thread completion order.
- **Nim-specific hazard:** Avoid iterating `std/tables.Table` or `std/sets.HashSet` when order affects floating-point accumulation; use dense sorted arrays/seqs or generational arena indices (Note 005). Also avoid relying on platform-dependent `std/hashes` for state fingerprints.

### 2.2 Multithreaded Determinism
- **Never use atomic-increment insertion into shared solver arrays:** As Catto (2024) notes, `atomic_fetch_add` avoids data races but turns OS scheduling and CPU boost clock variation into a hidden RNG that permutes contact order and alters iterative solver output.
- **Deterministic merge patterns:**
  - *Box2D v3:* Per-worker local bit arrays merged via bitwise `OR` on the main thread, yielding a fixed canonical traversal order without expensive sorting.
  - *Jolt / Rapier:* Per-worker scratch buffers merged in fixed worker-index order and/or sorted by canonical ID; Rapier's `parallel` solver is designed to produce results identical to sequential execution regardless of thread count.
- **For `nim-physics`:** Single-threaded Layers 0–4 inherit algorithmic determinism automatically if we obey canonical key ordering now; when Layer 6 (islands & parallel batches) arrives, adopt Box2D v3's bit-array OR merge or canonical sort before solver sweeps.

### 2.3 Compiler, Floating-Point & Cross-Platform Determinism
Modern 64-bit IEEE-754 SIMD/SSE2/NEON hardware executes `+`, `-`, `*`, `/`, and `sqrt` with identical rounding across x86-64, ARM64, and WASM (unlike legacy 80-bit x87 FPU spills). Three concrete traps remain:

1. **`-ffast-math` (and `-fassociative-math`, `-freciprocal-math`):** Reorders FP additions/multiplications, breaks IEEE-754 NaN/Inf/signed-zero rules, and breaks both determinism and accuracy. **Policy: strictly forbidden** in `nim-physics` builds.
2. **Fused Multiply-Add (FMA) contraction:** GCC and Clang default to `-ffp-contract=fast` on targets with FMA (e.g., `-march=native` on modern x86-64 AVX2/FMA or ARM64 NEON), fusing `a * b + c` into a single-rounding FMA instruction in optimized builds while leaving Debug builds unfused. **Fix:** Pass `-ffp-contract=off` to GCC/Clang (and `/fp:precise` on MSVC). Both Box2D v3 and Jolt mandate `-ffp-contract=off`.
3. **Transcendental functions (`sin`, `cos`, `atan2`, `acos`):** C `libm` implementations differ by 0.5–1 ULP across glibc, musl, macOS libSystem, and MSVC CRT. `sqrt` is IEEE-754 correctly rounded (maps directly to `sqrtsd`/`sqrtss`/`fsqrt`) and is deterministic across platforms.
   - *Jolt (`CROSS_PLATFORM_DETERMINISTIC`, ~8% overhead):* Replaces `sin`/`cos`/`atan2`/`acos` with custom deterministic math, forbids `std::sort`/`std::hash` in favor of custom QuickSort/Hash, and checks FPU rounding mode (round-to-nearest-even) and consistent FTZ/DAZ.
   - *Box2D v3:* Custom polynomial `b2ComputeCosSin` and custom `atan2f` (zero measurable perf hit).
   - *Rapier (`enhanced-determinism`):* Routes transcendentals through pure-Rust `libm` via `nalgebra::ComplexField` and disables `simd8` lane-width mixing.

**Two-tier determinism policy for `nim-physics`:**
- **Tier 1 — Same-Platform & Cross-Build Determinism (Default, always on):** Enforce `--passC:"-ffp-contract=off"` via root `config.nims` (for GCC/Clang), forbid `-ffast-math`, use zero internal RNG, and maintain canonical ordering. Guarantees **exact bitwise identity** across Debug, `-d:release`, `-d:danger`, and `-march=native` on the same OS/libm at zero runtime cost.
- **Tier 2 — Cross-Platform Bitwise Determinism (Future opt-in `-d:nimPhysicsCrossPlatformDet`):** When cross-OS/cross-arch lockstep is needed, swap `std/math` `sin`/`cos`/`atan2`/`acos` behind `src/nim_physics/math/scalar.nim` wrappers for pure-Nim deterministic polynomial/argument-reduced implementations, and use deterministic tie-breaking sorts.

### 2.4 Rollback & State-Hash Verification
- Box2D v3 CI verifies determinism with a canonical scenario (*Falling Hinges*) asserting exact `(sleepStep, transformHash)`.
- Jolt's `StateRecorder` snapshots and rewinds state before every step to verify single-step replay identity.
- **Canonical float hashing rule:** IEEE-754 has two zero bit patterns (`+0.0` = `0x0000...` and `-0.0` = `0x8000...`). Before hashing a `float32`/`float64` via `cast[uint32]`/`cast[uint64]`, normalize `if v == T(0): T(0) else: v` so `-0.0` and `+0.0` hash identically. Use FNV-1a 64-bit (`offset = 0xcbf29ce484222325'u64`, `prime = 0x100000001b3'u64`) — portable, dependency-free, identical on 32/64-bit platforms.

---

## 3. Empirical Verification on Nim 2.4.4 + GCC 14.2.0

Tested a 10,000-step coupled Kepler kick-drift-kick Verlet + quaternion `integrateWorldOmega` + rotation feedback simulation using actual `nim_physics/math/{vec3,quat}` on this workstation (Nim 2.4.4, GCC 14.2.0, Linux x86-64, ARC), hashing all 13 state scalars (`x, v, q, w`) with canonical FNV-1a 64-bit:

| Build Configuration | `float64` State Hash | `float64` Final Energy | `float32` State Hash | `float32` Final Energy | Matches Debug? |
|---|---|---|---|---|---|
| Debug (`nim c`) | `0x154c5cd5d854bddc` | `-0.74998584381905586` | `0x88bc4a42e026777b` | `-0.749977648` | Baseline |
| Release (`-d:release`) | `0x154c5cd5d854bddc` | `-0.74998584381905586` | `0x88bc4a42e026777b` | `-0.749977648` | **Exact match** |
| Release + `-march=native` (GCC default `fp-contract=fast`) | `0x4e9eba908dbefc90` | `-0.74998584381904787` | `0xd86f2e2dc055eb3c` | `-0.749987900` | **DIVERGED (FMA)** |
| Release + `-march=native -ffp-contract=off` | `0x154c5cd5d854bddc` | `-0.74998584381905586` | `0x88bc4a42e026777b` | `-0.749977648` | **Exact match** |
| Release + `-ffast-math` | `0x17c19b146aa0b29b` | `-0.74998584381906397` | `0x77ed99c1056252d0` | `-0.749996126` | **DIVERGED** |
| Danger + `-ffp-contract=off` | `0x154c5cd5d854bddc` | `-0.74998584381905586` | `0x88bc4a42e026777b` | `-0.749977648` | **Exact match** |

**Key takeaway:** Adding `--passC:"-ffp-contract=off"` to root `config.nims` makes Debug, `-d:release`, `-d:danger`, and `-march=native` **100% bitwise identical** in both `float32` and `float64`.

---

## 4. Cross-Precision (`float32` vs `float64`) Invariant Policy

Because `nim-physics` is generic over `T: SomeFloat`:
- Every integrator and rotational invariant test runs in **both** `float64` and `float32`, with tolerances scaled from `eps[T]()` (`std/fenv.epsilon(T)`) rather than magic constants (exception: high-order convergence-ratio tests like I-1 where `float32` rounding floors 4th-order methods at `h = 0.025` run in `float64`, while `float32` verifies bounded error).
- Add an explicit **cross-precision agreement check (D-3)**: on short smooth trajectories (e.g., 100 steps of harmonic oscillator and axisymmetric top), `float32` and `float64` trajectories must agree within a tight `float32`-scaled bound (`<= 1e3 * eps[float32]() * steps`), catching accidental `float64`/`float32` constant truncation or formula divergence.

---

## 5. Build Slice 2 Pre-Flight Checklist (Cycle 7, Slot 3)

Reconciles Note 002 (§4–§5) with the actual Slice 1 implementation (`src/nim_physics/math/{scalar,vec3,mat3,quat,inertia}.nim`) and today's determinism findings.

### 5.1 Files to Create / Update
1. `config.nims` (repo root):
   - When compiling with GCC or Clang, pass `switch("passC", "-ffp-contract=off")`.
   - Do not hardcode `--mm:arc` in a way that blocks testing `--mm:orc`, or only set default if not overridden.
2. `src/nim_physics/determinism.nim`:
   - `StateHasher* = object` wrapping `h: uint64` (FNV-1a 64-bit, init `0xcbf29ce484222325'u64`).
   - `initStateHasher*(): StateHasher`
   - `update*[T: SomeFloat](s: var StateHasher; v: T)` (normalizes `-0.0` to `+0.0`, hashes `cast[uint32]` / `cast[uint64]`).
   - `update*[T: SomeFloat](s: var StateHasher; v: Vec3[T])`
   - `update*[T: SomeFloat](s: var StateHasher; q: Quat[T])`
   - `finish*(s: StateHasher): uint64`
3. `src/nim_physics/integrators.nim`:
   - Imports: `std/math`, `./math/vec3`.
   - Types:
     ```nim
     type
       ParticleState*[T: SomeFloat] = object
         x*, v*: Vec3[T]
       AccelFn*[T: SomeFloat] = proc (x: Vec3[T]): Vec3[T] {.closure.}
     ```
   - Compile-time Yoshida 4th-order constants (`float64` exact, cast to `T`):
     `cbrt2 = pow(2.0, 1.0 / 3.0)`, `w1 = 1.0 / (2.0 - cbrt2)`, `w0 = -cbrt2 * w1`, `c1 = w1 / 2.0`, `c2 = (w0 + w1) / 2.0`, `d1 = w1`, `d2 = w0`.
   - Procs:
     - `stepSymplecticEuler*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T)`
     - `stepVerlet*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T)` (kick-drift-kick)
     - `stepYoshida4*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T)` (doc note: conservative smooth fields only; never inside contact pipeline due to negative substep `d2 = w0 < 0`)
     - `stepRK4*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T)` (accuracy reference)
4. `src/nim_physics/rotation_dynamics.nim`:
   - Imports: `std/math`, `./math/[scalar, vec3, mat3, quat]`.
   - Types:
     ```nim
     type
       GyroMode* = enum
         gmNone
         gmImplicitEuler
         gmSplitting
     ```
   - Body-frame primitives (principal diagonal inertia `iBody: Vec3[T]`):
     - `eulerRhsBody*[T: SomeFloat](wBody, iBody, torqueBody: Vec3[T]): Vec3[T]`
     - `gyroImplicitEulerBody*[T: SomeFloat](wBody, iBody: Vec3[T]; h: T; iterations: int = 1): Vec3[T]` — Catto (2015) / Bullet body-frame implicit Euler with Jacobian `J = I_b + h * (skew(w) * I_b - skew(I_b * w))`, solved via `inverse(J)` from `math/mat3`; optional `iterations` parameter lets Cycle 7 measure 1 vs 2–3 Newton iterations (answering Cycle 1's open question!).
     - `freeRigidSplitStep*[T: SomeFloat](q: var Quat[T]; lBody: var Vec3[T]; iBody: Vec3[T]; h: T)` — McLachlan (1993) symmetric 1(h/2) 2(h/2) 3(h) 2(h/2) 1(h/2) Lie–Poisson splitting. Body-frame sub-rotation about axis `i` by angle `phi = subDt * lBody[i] / iBody[i]` rotates `lBody` by `-phi` (active body-frame momentum precession) and right-multiplies `q = q * dq` (with final `normalize(q)`). Verify sign with finite-difference test R-1!
   - World-frame convenience wrapper:
     - `stepRigidRotation*[T: SomeFloat](q: var Quat[T]; wWorld: var Vec3[T]; iBody: Vec3[T]; torqueWorld: Vec3[T]; h: T; mode: GyroMode = gmImplicitEuler)`:
       - `gmNone`: explicit torque kick in body/world frame + `integrateWorldOmega(q, wWorld, h)`.
       - `gmImplicitEuler`: transform `wWorld` and `torqueWorld` to body frame via `rotate(conj(q), ...)`, apply explicit torque impulse + `gyroImplicitEulerBody`, transform back to world frame, advance `q = integrateWorldOmega(q, wWorld, h)`.
       - `gmSplitting`: Strang-split external torque half-kicks (`h/2`) around `freeRigidSplitStep(q, lBody, iBody, h)`, converting `wWorld <-> lBody`.
5. `src/nim_physics.nim`:
   - Re-export `nim_physics/determinism`, `nim_physics/integrators`, and `nim_physics/rotation_dynamics`.
6. `tests/test_integrators_and_rotation.nim`:
   - Implement all Note 002 §5 tests: **I-1..I-5**, **R-1..R-7** (both `float64` and `float32` where applicable).
   - Add determinism tests:
     - **D-1:** Same-process replay hash equality via `StateHasher` on Kepler + Dzhanibekov runs (f32 and f64).
     - **D-2:** Verify `-0.0` and `+0.0` produce identical `StateHasher` output; verify in build wake that `nim c` (Debug) and `nim c -d:release` produce identical state hashes under `config.nims`.
     - **D-3:** Cross-precision f32 vs f64 bounded agreement on harmonic oscillator and axisymmetric top.
   - **Remember Slice 1 lesson (Note 004 §4):** Never write `vec3[T](...)` inside a generic proc when module `vec3` is imported; always rely on argument type inference `vec3(T(0), ...)`.

---

## 6. Cartograph Search & Cycle 7 Extraction Plan

- **Search performed (Cycle 6):**
  - Confirmed `.cartograph/` symlink is active (`departments -> .../Departments`, `library -> .../Widget_Library`).
  - `.cartograph/departments/`: only `woodworking` (no physics/gamedev department).
  - `.cartograph/library/`: `universal-quat3d-nim` v1.0.0, `universal-aabb3d-nim` v1.0.0 (both extracted in Slice 1), plus 5 Python `modeling/` widgets.
  - Searched `widget.json` across `.cartograph/library` for `integrat|verlet|symplectic|euler|rk4|yoshida|gyro|physics|determinis|hash|crc|fnv`: **no matching widgets** for Slice 2 integrators, rotational dynamics, or deterministic state hashing.
  - Inspected `cg/universal_quat3d_nim/src/quat3d_lib.nim`: defines standalone `Vec3`/`Mat3`/`Quat` types (required by Cartograph's zero-widget-dependency rule). Internal `nim_physics` Slice 2 modules should import `nim_physics/math/{scalar,vec3,mat3,quat}` so all engine layers share one canonical type identity.
- **Cycle 7 Extraction Targets (after `nimble test` passes under both `--mm:arc` and `--mm:orc`):**
  1. `universal-symplectic-integrators-nim` — self-contained generic `T: SomeFloat` 3D symplectic Euler, Verlet, Yoshida4, and RK4 integrators.
  2. `universal-rigid-rotation-nim` — self-contained generic `T: SomeFloat` 3D rigid-body rotational dynamics (Catto/Bullet implicit Euler gyroscopic solver + McLachlan Lie–Poisson splitting).
  3. `universal-fp-state-hash-nim` (optional if clean and fast) — canonical FNV-1a 64-bit IEEE-754 float state hasher with `-0.0` normalization.

---

## 7. References

- E. Catto, "Determinism", Box2D Blog, Aug 27, 2024 — https://box2d.org/posts/2024/08/determinism/
- J. Rouwe, Jolt Physics Architecture ("Deterministic Simulation" & "Rolling Back a Simulation") — https://github.com/jrouwe/JoltPhysics/blob/master/Docs/Architecture.md
- Dimforge, Rapier User Guide: Determinism — https://rapier.rs/docs/user_guides/templates/determinism
- IEEE Std 754-2008 / 754-2019, *Standard for Floating-Point Arithmetic* (correctly rounded `+`, `-`, `*`, `/`, `sqrt`; signed zero).
- GCC 14.2 Documentation, `-ffp-contract=off` and `-ffast-math` semantics.
