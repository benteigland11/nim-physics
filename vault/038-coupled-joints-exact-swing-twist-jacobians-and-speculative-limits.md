# Note 038 — Coupled Schur-Complement Joints, Exact Analytical Swing-Twist Jacobians & Speculative Limits

*Cycle 37 (Slot 1 — Research, synthesis, vault building), 2026-12-18. Diagnostics: `/tmp/c37/diag1.nim`–`diag8.nim` (compiled `nim c -r -d:release --mm:arc --path:/workspace/nim-physics/src`, Nim 2.4.4, `-ffp-contract=off` via repo `config.nims`; not committed).*

## 1. Executive Summary

Cycle 36 (Note 037 §7) left five open defects/questions in the extended joint prototype:
1. `0.105 m` transient anchor separation when swing/twist limits engage on a `6 m/s` kick (vs `5.55 mm` unlimited ball-socket baseline).
2. `0.116 m` transient perpendicular drift on a vertical prismatic slider under a `3 m/s` lateral kick, plus `1.87 cm` overshoot and `-0.50 m` rebound on horizontal prismatic limits hit at `4 m/s`.
3. `scGrav` (`80°×20°` horizontal limb under gravity) showing `18°–37°` twist excess, `21°–36°` swing excess, and severe `float32`/`float64` divergence.
4. Breakable joint threshold semantics (substep-dependent peak `|λ|/h` vs end-of-frame `|λ_last|/h` missing impacts).
5. `180°` swing singularity policy.

All five are diagnosed and solved mathematically and empirically in both `float32` and `float64`:

1. **Root cause of anchor separation (`0.105 m`) & prismatic lateral drift (`0.116 m`): uncoupled effective mass in `TGS_Soft`.** For a slender limb with `m = 1 kg`, `I_com = 0.00667 kg·m²`, and lever arm `r = 0.5 m` (or `1.0 m`), the free-body anchor effective mass is `m_eff = (1/m + r²/I)^-1 = 0.0260 kg` (`0.0066 kg` at `r = 1 m`), **38.5×–151× smaller** than the body's mass. Ross Nordby's mass-independent soft stiffness `k = m_eff ω²` therefore drops the effective natural frequency from `30 Hz` to **`4.83 Hz`** (`2.44 Hz` for prismatic) the moment an angular lock or limit restricts rotation.
   - **Fix (Weld 6×6 & Prismatic 5×5):** Eliminate the 3×3 angular block into the linear block via its exact **Schur complement** `S = K_ll - C^T K_aa^-1 C`. Weld cantilever sag drops **7.27×** (`2.006 mm -> 0.2761 mm`, `maxAng = 0.000000 rad`, mass-independent across `1/10/100 kg`); prismatic lateral kick drops **33.8×** (`116.05 mm -> 3.429 mm`, late drift `6.13e-20 m`, `maxAng` **69.6×** smaller).
   - **Fix (Swing-Twist unilateral limits):** Solve each active angular limit row **Schur-coupled** with the 3×3 linear anchor (`kEff = a^T(I_A^-1+I_B^-1)a - c^T K_p2p^-1 c`, simultaneously applying `dP = -K_p2p^-1 c dλ`), AND include the exact coupled soft damping term `-impulseCoeff * K_p2p^-1 * C * L` in the linear block so `K_ll P + C L` is damped consistently. On the `6 m/s` kick, anchor separation drops **19.0×** (`105.4 mm -> 5.546 mm`, matching the `5.5455 mm` unlimited ball-socket baseline to 4 digits) and swing overshoot drops **17.2×** (`12.72° -> 0.74°`).
2. **Root cause of `scGrav` `37°` twist excess, `+24.1 J` energy explosion & `f32`/`f64` divergence: non-conservative approximate Jacobians.** Finite-difference verification proved that the naive twist axis `rotate(cA * sw, x̂)` has a **`25.54°` angular error** at `50°` swing relative to the true gradient `∇_ω τ`, and radial/chord swing-ellipse axes violate `J ∥ ∇C_sw`, pumping artificial energy (`maxE = +24.1 J` from `E0 = 0`) into chaotic motion that amplifies `f32` rounding.
   - **Fix:** Use the **exact analytical Jacobians** of `τ(q_rel)` and `C_sw(q_rel) = (sw.y/a_y)² + (sw.z/a_z)² - 1` (verified to `2.27e-10` and `7.37e-09` against central finite differences). This needs **zero iterative Newton/bisection ellipse solver**, is strictly conservative (`maxE = -0.004 J`, zero energy gain!), cuts `scGrav 80°×20°` anchor separation **200×** (`146–174 mm -> 0.7239 mm`), swing excess **11×–19×** (`20.96°/35.67° -> 1.85°`), twist excess **30×–60×** (`18.31°/37.33° -> 0.62°`), and restores **4-digit `f32`/`f64` identity**.
3. **Root cause of prismatic limit rebound (`0.51867 m -> -0.5016 m`): skipped relaxation pass & missing speculative limit.** Running violated limits in the `useBias = false` relaxation pass + Box2D-v3-style speculative limit activation (`bias = err / h` in velocity pass only; warm-start only when violated) gives **`maxX = 0.500000 m`**, **`minAfterHit = 0.500000 m`**, **`finalVx = 0.000000 m/s`** — zero overshoot and zero rebound.
4. **Breakable joint semantics:** Frame-averaged `|∑_s λ_s| / dt` equals `mg` under static load (`9.810 N`) AND `m|Δv|/dt + mg` under impact (`129.810 N` for `Δv = -2 m/s`), **identical to 6 digits across `substeps = 2, 4, 8`** (unlike `|λ_last|/h` which misses impacts, or `max_s |λ_s|/h` which scales linearly with substeps).
5. **180° swing singularity guard:** Clamp `swW = max(sw.w, T(0.05))` in the exact Jacobians and disable the twist limit when `sw.w < T(0.05)` (`θ_swing > 174.3°`). Verified under a `14 m/s` kick in a `170°×170°` cone (`minSwW = 0.0653`, `sep = 16.07 mm`, `swExc = 2.51°`, `twExc = 0.50°/0.51°`).

## 2. Exact Mathematical Derivations

### 2.1 Schur-Complement Coupling for `TGS_Soft` Equalities (Weld 6×6 & Prismatic 5×5)

In `TGS_Soft`, a coupled equality block with linear impulses `P` (dim 3 for Weld, dim 2 for Prismatic) and angular impulses `L` (dim 3) satisfies:

```
[ K_ll   C^T ] [ dP ] = -massCoeff * [ vRel + biasRate * e_l ] - impulseCoeff * [ K_ll   C^T ] [ P ]
[  C    K_aa ] [ dL ]                [ wRel + biasRate * e_a ]                  [  C    K_aa ] [ L ]
```

where column `j` of `C` (3×3 or 3×2) is `c_j = I_A^-1 (r_A × n_j) + I_B^-1 (r_B × n_j)` and `K_aa = I_A^-1 + I_B^-1`. Multiplying by the full inverse gives `[dP; dL] = -massCoeff * K_full^-1 * rhs - impulseCoeff * [P; L]`. Eliminating `x_a` via `K_aa^-1`:

1. `u_j = K_aa^-1 c_j`
2. Schur complement `S = K_ll - C^T U` (3×3 for Weld, 2×2 for Prismatic; SPD whenever `imA + imB > 0`)
3. `kInvRhsA = K_aa^-1 * (rhs_a * massCoeff)`
4. `b_l = -(rhs_l * massCoeff) + C^T kInvRhsA`
5. `x_l = S^-1 b_l`, `x_a = -(kInvRhsA + U x_l)`
6. `dP = x_l - impulseCoeff * P`, `dL = x_a - impulseCoeff * L`

For a static-dynamic cantilever (`imA = 0`), `C^T K_aa^-1 C = -[r_B]_× I_B^-1 [r_B]_×` cancels the rotational term in `K_ll` identically, leaving `S = imB · I`: the linear spring sees the body's true mass `m_B` with `ρ_GS = 0`.

### 2.2 Schur-Coupled Unilateral Angular Limits + Exact Coupled Soft Damping (Swing-Twist)

When a ball-socket linear anchor (`K_ll = p2pK`) is solved alongside active unilateral angular limits `L = ∑_k a_k λ_k`:

1. **Linear 3×3 block** includes the exact cross-damping term `-impulseCoeff * K_ll^-1 * c(L)` where `c(L) = (I_A^-1 L) × r_A + (I_B^-1 L) × r_B`:
   `dP = -K_ll^-1 ((vRel + bias) * massCoeff + c(L) * impulseCoeff) - linImp * impulseCoeff`.
   Without this term, `-linImp * impulseCoeff` damps the static reaction `-K_ll^-1 c(L)` by ~31% per iteration, causing `0.27–0.42 m` anchor separation under sustained gravity loads.
2. **Each active angular limit row** along unit world axis `a`:
   - `cVec = (I_A^-1 a) × r_A + (I_B^-1 a) × r_B`, `kInvC = K_ll^-1 cVec`
   - `kEff = max(a^T (I_A^-1 + I_B^-1) a - cVec · kInvC, 1e-6 · kAngRaw)` (equals `(I_com + m r²)^-1` for a static-dynamic limb!)
   - `dl = -(wRel · a + bias) / kEff * massCoeff - impulseCoeff * imp`, clamped to `λ ≥ 0` (lower) or `λ ≤ 0` (upper)
   - Apply `applyAng(a * dImp)` AND `applyLin(-kInvC * dImp)` simultaneously, accumulating `linImp += -kInvC * dImp`.

### 2.3 Exact Analytical Jacobians of Swing-Twist Decomposition

Let `q_rel = conj(c_A) · c_B · conj(q_0) = q_sw · q_tw` with `q_sw = (0, s_y, s_z, s_w)` (`s_w > 0`) and `q_tw = (t_x, 0, 0, t_w)`. Under relative angular velocity `ω_cA = rotate(conj(c_A), ω_B - ω_A)`, `q̇_rel = ½ (0, ω_cA) · q_sw · q_tw`. Multiplying on the right by `conj(q_tw)` and enforcing `q̇_sw,x = 0`:

- **Exact twist-angle Jacobian** (`τ = 2 atan2(t_x, t_w)`, `τ̇ = J_tw · ω_cA`):
  `J_tw = (1, s_z / s_w, -s_y / s_w)`
  Normalized world axis `a_tw = normalize(rotate(c_A, J_tw))`, scale `|J_tw|`, normalized constraint error `cErrNorm = (τ - τ_lim) / |J_tw|`.
  *(Verified against central finite differences at 50° swing: error `2.27e-10`; naive `rotate(c_A · q_sw, x̂)` was off by `25.54°`.)*

- **Exact quaternion swing-ellipse Jacobian** (`C_sw = (s_y/a_y)² + (s_z/a_z)² - 1 ≤ 0`, `a_y = sin(θ_y/2)`, `a_z = sin(θ_z/2)`, `Ċ_sw = J_sw · ω_cA`):
  `∂s_y / ∂ω_cA = (-s_z, ½(s_w - s_z²/s_w), ½(s_y s_z / s_w))`
  `∂s_z / ∂ω_cA = ( s_y, ½(s_y s_z / s_w), ½(s_w - s_y²/s_w))`
  `J_sw = (2 s_y / a_y²) (∂s_y / ∂ω_cA) + (2 s_z / a_z²) (∂s_z / ∂ω_cA)`
  Normalized world axis `a_sw = normalize(rotate(c_A, J_sw))`, scale `|J_sw|`, normalized constraint error `cErrNorm = C_sw / |J_sw|`.
  *(Verified against central finite differences at 50° swing, 80°×20° ellipse: error `7.37e-09`. Zero Newton/bisection solver required.)*

- **Singularity guard (`θ_swing -> 180°`):** Clamp `s_w = max(q_sw.w, T(0.05))` in `J_tw, J_sw`; skip twist limit when `q_sw.w < T(0.05)` (`θ_swing > 174.3°`).

### 2.4 Speculative Limits & `TGS_Soft` Relaxation Rules (Prismatic & Hinge)

For any unilateral limit with signed error `err` (`loErr = s - lower ≤ 0` violated, `hiErr = s - upper ≥ 0` violated):
1. **Warm start:** Only apply `limImp` if currently violated (`loErr ≤ 0` or `hiErr ≥ 0`); otherwise reset `limImp = 0`.
2. **Velocity pass (`useBias = true`):**
   - Violated: soft bias `soft.biasRate * err`, `soft.massCoeff`, `soft.impulseCoeff`.
   - Speculative (unviolated, but `err + v_s * h` crosses limit): hard speculative bias `err / h`, `massCoeff = 1`, `impulseCoeff = 0`.
3. **Relaxation pass (`useBias = false`):** Solve **only currently violated** limits with `bias = 0`, `massCoeff = 1`, `impulseCoeff = 0`. Never run speculative rows with `bias = 0` in relaxation.

## 3. Empirical Measurements (Nim 2.4.4, `-d:release --mm:arc`, `-ffp-contract=off`)

### 3.1 Weld 6×6 Schur-Coupled Cantilever (10 s, 30 Hz, `f64`)
| Mass | Uncoupled `maxSep` / `maxAng` (Note 037) | **6×6 Schur `maxSep` / `maxAng`** | Improvement |
|---|---|---|---|
| `1 / 10 / 100 kg` | `2.0063e-03 m` / `3.4645e-03 rad` | **`2.761002e-04 m` / `0.000000e+00 rad`** | **7.27× sep, exact 0 ang** |

### 3.2 Prismatic 5×5 Schur-Coupled & Speculative Limits (`f64`)
| Scene | Uncoupled / Proto (Note 037) | **Cycle 37 Solution** | Improvement |
|---|---|---|---|
| Vertical slider, `3 m/s` lateral + spin (30 Hz) | `maxPerp = 1.1605e-01 m`, `late = 3.881e-03 m`, `ang = 1.169e-01` | **`maxPerp = 3.4288e-03 m`, `late = 6.131e-20 m`, `ang = 1.680e-03`** | **33.8× peak, machine-0 late** |
| Same, 60 Hz | `maxPerp = 6.0846e-02 m`, `late = 2.980e-04 m` | **`maxPerp = 7.7582e-04 m`, `late = 1.533e-20 m`** | **78.4× peak** |
| Horizontal slider `±0.5 m`, `v0 = 4 m/s` | `maxX = 0.51867`, rebound `-0.50160`, `fin = -0.10309` | **`maxX = 0.500000`, `minAfter = 0.500000`, `fin = 0.500000`, `vx = 0.000000`** | **Zero overshoot & zero rebound** |

### 3.3 Swing-Twist Exact Analytical Jacobians + Schur Coupling (30 Hz, 10 s, `f32` & `f64`)
| Scene | Cone | `f32` `sep` / `swExc` / `twExc` / `maxE` | `f64` `sep` / `swExc` / `twExc` / `maxE` | Note 037 Proto (`f64`) |
|---|---|---|---|---|
| `6 m/s` kick | 45×45 | `5.546e-3` / `0.74°` / `0.39°` / `17.099` | `5.546e-3` / `0.74°` / `0.39°` / `17.099` | `1.054e-1` / `12.72°` / `0.53°` |
| `6 m/s` kick | 60×25 | `5.546e-3` / `0.29°` / `0.16°` / `17.067` | `5.546e-3` / `0.29°` / `0.16°` / `17.067` | `13.26°` |
| `6 m/s` kick | 80×20 | `5.546e-3` / `2.51°` / `1.07°` / `17.067` | `5.546e-3` / `2.51°` / `1.07°` / `17.067` | `13.46°` |
| `scGrav` (`E0=0`) | 45×45 | `1.632e-3` / `0.85°` / `0.34°` / `-0.004` | `1.631e-3` / `0.85°` / `0.34°` / `-0.004` | `5.60°` / `7.26°` |
| `scGrav` (`E0=0`) | 60×25 | `8.153e-4` / `0.88°` / `0.69°` / `-0.004` | `8.153e-4` / `0.88°` / `0.69°` / `-0.004` | `20.00°` |
| `scGrav` (`E0=0`) | 80×20 | `7.239e-4` / `1.85°` / `0.62°` / `-0.004` | `7.239e-4` / `1.85°` / `0.62°` / `-0.004` | `1.74e-1` / `35.67°` / `37.33°` |
| `15 rad/s` twist | 45×45 | `2.327e-3` / `0.02°` / `1.17°` | `2.327e-3` / `0.02°` / `1.17°` | `1.62°` |
| `14 m/s` kick | 45×45 | `1.586e-2` / `5.98°` / `-29.98°` | `1.586e-2` / `5.98°` / `-30.00°` | `28.40°` |
| `14 m/s` near-sing | 170×170 | `1.607e-2` / `2.51°` / `0.50°` (`minSwW=0.0653`) | `1.607e-2` / `2.51°` / `0.51°` (`minSwW=0.0653`) | — |

### 3.4 Breakable Weld Force Semantics Across Substep Counts (`1 kg`, `dt = 1/60`, `f64`)
| Substeps | Static `|∑λ|/dt` | Static `max|λ|/h` | Impact `Δv=-2` `|∑λ|/dt` | Impact `max|λ|/h` | Impact `|λ_last|/h` |
|---|---|---|---|---|---|
| 2 | `9.810 N` | `9.810 N` | **`129.810 N`** | `249.810 N` | `9.810 N` (missed) |
| 4 | `9.810 N` | `9.810 N` | **`129.810 N`** | `489.810 N` | `9.810 N` (missed) |
| 8 | `9.810 N` | `9.810 N` | **`129.810 N`** | `969.810 N` | `9.810 N` (missed) |

## 4. Cartograph Impact

Re-verified `.cartograph/library/` (23 `universal-*` Nim widgets; no joint/swing-twist widget exists). The exact analytical Jacobian formulation simplifies our planned Build Slice 10 extraction **`universal-swing-twist3d-nim`**:
- Pure generic `T: SomeFloat` math with zero external dependencies and zero iterative ellipse solver:
  - `swingTwistDecompose(q)` (double-cover canonicalized, minimal-twist fallback at `s < eps`)
  - `swingTwistAngles(sw, tw)`
  - `twistLimitJacobian(sw)` -> `(axisLocal, scale, nearSingularity)`
  - `swingEllipseLimit(sw, swingY, swingZ)` -> `(violation, axisLocal, scale)`
- Reuse `universal-quat3d-nim` / `math/quat.nim`, `universal-onb3d-nim` (`duffOnb`), and `universal-fp-state-hash-nim`.

## 5. Ready for Slot 2 (Cycle 38) Pre-Flight Spec

All mathematical and numerical blockers from Cycle 36 are resolved. Slot 2 (Cycle 38) will audit `src/nim_physics/dynamics/{joints,world,islands}.nim` for live codebase traps and freeze the exact Build Slice 10 APIs, flat `JointDef`/`JointState` memory layout, tightened `JX-1..JX-9` gates (e.g., `scGrav 80×20` `sep < 2e-3 m`, `swExc < 3°`, `twExc < 2°`, `maxE <= E0`, prismatic `maxX <= 0.5005 m` with zero rebound), and `universal-swing-twist3d-nim` extraction spec.

## 6. References

- Catto, E. (2011, 2024). *Soft Constraints* (GDC 2011); *Box2D v3 `b2SolvePrismaticJoint` / `b2SolveContacts`* (speculative constraints, TGS_Soft relaxation pass). https://github.com/erincatto/box2d
- Nordby, R. *BEPUphysics v2* mass-independent soft constraint coefficients.
- van den Bergen, G. (2016). *Rotational Joint Limits in Quaternion Space*, GDC 2016 / Game Engine Gems 3.
- Rouwe, J. *Jolt Physics* `SwingTwistConstraintPart.h`, `FixedConstraint.cpp`, `SliderConstraint.cpp`. https://github.com/jrouwe/JoltPhysics
- Internal: Note 037 (Cycle 36 extended joint suite prototype & open questions).
