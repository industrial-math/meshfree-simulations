# Boundary retest of HyperCloudCore / HyperCloud main_dev after the fixes (2026-11-13)

Retest of `reports/2026-11-12-boundary-tests.md` on the fixed main_dev, plus six new tests (B11–B16).

| | |
|---|---|
| Code | HyperCloudCore main_dev `e60b0fb` (#45: corner ghosts in their own face, wall acceleration in `WallPoint`, host sweeps on devices, closures in shape strings, jitter clearance), HyperCloud main_dev `e7c38cc` (#20: slip-wall pressure of an accelerating wall) |
| Environments | `env_bnd` / `env_bnd_cuda` now take both packages from `vendor/` (a `git archive` of the two commits, `vendor/*/COMMIT`; untracked, synced to the cluster with the project). The GitHub mirrors stopped at the old main_dev (the mirror workflow now covers `main` and `claude/*` only), and the cluster cannot read the private Forgejo repos |
| Tests | `experiments/Boundary/` (B1–B16 and diagnostic variants), `tools/boundary_check.jl` (criteria of the first report unchanged; B11–B16 with criteria written before their runs), probes and patches in `tools/` |
| Runs | local CPU (12 threads, Float64): everything except B14 beyond 10 × 100 and B12 at 800 × 240; cluster: 3-D at 120 (CPU), B14 (CPU), B12 800 × 240, B15 and the GPU comparisons (CUDA) |

**Verdict: FAIL, but much closer.** Three of the four blockers of the first report are fixed and verified: slip walls at
corners (free streams exact to 5·10⁻¹⁶ in 2-D and 3-D, wedge corners clean), moving pieces on CUDA (runs and agrees with
the CPU), closures in shape strings (bitwise identical runs). Two defects remain for a release:

1. **The new wall-acceleration term breaks rotating walls (regression).** A gas at rest around a disc rotating about its
   centre is no longer at rest: max |ρ − 1| = 1.4 / 1.1 / 1.0 % for N = 100 / 200 / 400 (before #20: 10⁻¹⁵). `SlipWall`
   uses the material acceleration of the wall points (centripetal, ω²r, normal to the surface), but the disc's surface does
   not move. Confirmed: the same slip wall without the term (`tools/patches/slip_no_accel.jl`) keeps the gas at rest to
   7·10⁻¹⁶.
2. **`ExtrapolationBC` on CUDA in Float64 is wrong** (finding 2b of the first report, still present and now seen in 2-D and
   3-D): on uniform data the outflow ghosts drift, 3.9·10⁻⁴ (2-D free stream, VK) and 1.2·10⁻⁴ (3-D) at the outflow,
   1.3·10⁻³ in 1-D after t = 0.06, growing. The same runs in Float32 on the same GPUs stay at 2·10⁻⁷, the CPU at 5·10⁻¹⁶.
   Seen on a GTX 1070, an RTX A4000 and an A30.

Further findings: static curved walls are first order (B13; the missing curvature terms of the mirror, confirmed for the
pressure part with a patch), one particle still starts on the corner of a moving face and a static wall, and the
transverse-velocity criterion of the 3-D shock (B8) fails on noise at the shock front, not at the walls.

## Results

| Test | Before (2026-11-12) | Now |
|---|---|---|
| B1–B3, B4a, B9 (1-D shocks, pistons, rarefaction, acoustics, BGK walls) | PASS | **PASS**, identical or slightly better (B2 mass −1.5·10⁻⁴ → −3.7·10⁻⁵) |
| B4b oscillating piston (accelerating wall) | first order next to the face: 5.9 / 3.1 / 1.6 / 0.48 % of the amplitude (N = 300 … 2400) | 2.3 / 0.51 / 0.63 / 0.18 % (unlimited MUSCL3): 2.5–6× smaller, still irregular on the jittered cloud; with EPD1 ~1 % at 2400 (MOOD acting on the 10⁻⁴ amplitude) |
| B5 2-D channel piston | PASS | **PASS** (plateau within 0.02 %, shock 0.03–0.3 h) |
| B6 Mach 2 wedge | PASS, but corners: p = 3.56 (exact 2.19) at the ramp/outflow corner, ρ = 1.33 (1.4) at the inflow corner | **PASS**: post-shock within 0.01 %, β within 0.01°; corners p = 2.08, ρ = 1.400 |
| B7 discs: translating vs static | PASS (5.0·10⁻³ at 400²) | **PASS** (5.0·10⁻³) |
| B7 rotating disc in a gas at rest | PASS (10⁻¹⁵) | **FAIL**: 1.4 / 1.1 / 1.0 % (regression, finding 1) |
| B8 3-D shock reflection | edges: transverse velocity 8.6–9.1 %, ρ = 0.92 at the inflow edge | plateau within 0.05 % (VK), shock 0.02–0.45 h, L1 order 1.05–1.15; transverse velocity 1.5–2.2 %: **FAIL** of that criterion, but as large at the faces and in the interior as at the edges (all at the shock front): shock noise of the jittered 3-D cloud, not the walls |
| B10 free stream along slip walls | FAIL (blow-up) | **PASS**: 5–7·10⁻¹⁶ in 2-D (up to 400 × 100) and 3-D (up to 120 × 24 × 24) |
| B11 closures in shape strings (new) | MethodError | **PASS**: bitwise identical to B5 |
| B12 shock reflection in a channel (new) | – | **PASS**: regions 2 and 3 within 0.07 % (VK) / 0.03 % (EPD1) at 400 × 120, region 3 parallel to the wall; 800 × 240 left out (GPU job pending) |
| B13 potential vortex between curved static walls (new) | – | **FAIL** (first order): L1(ρ) order 0.8–1.1, near-wall u_θ order ~0.7; with the curvature pressure term (patch) L1(ρ) 1.7 → 0.30·10⁻³ at 400², order 1.5 (finding 3) |
| B14 BGK Stokes layer at a sliding diffuse wall (new) | – | **PASS**: velocity profile within 0.55 % (VK) / 1.5 % (EPD2) of U at 40 × 400 (from 6 / 14 % at 10 × 100), velocity of the wall row 0.94–0.97 U (slip of the Knudsen layer at τ = 10⁻³, shrinking with N), mass +3·10⁻⁵ |
| B15 Mach 3 step, new slip walls vs old custom walls (new) | – | **PASS**: relative L1 difference of ρ at t = 4 (240 × 80, CPU Float64) 1.9 % (VK) / 3.2 % (EPD1), both stable, the same peak density at the step corner (5.60 vs 5.56); the convex step corner and the closure tag map (`t -> t + 4`) work; 480 × 160 left out (GPU jobs still running) |
| B16 3-D ball: translating vs static (new) | – | **PASS**: difference 6.5 → 2.7 % (40³ → 60³), no sweep warnings |
| GPU: moving pieces | crash | **runs**; VK Float64 within 2–5·10⁻⁷ of the CPU (translating and rotating disc, channel piston 2·10⁻⁶) |
| GPU: `ExtrapolationBC` | 1-D drift | **FAIL** in Float64 in 1-D, 2-D and 3-D (finding 2) |

## Findings

### 1. Rotating walls: the slip wall's pressure term uses the wrong acceleration (regression of #20)

`SlipWall` (HyperCloud #20) sets `p' = p − 2dρ (n·a)` with `a = WallPoint.acceleration`, the material acceleration of the
wall points (HyperCloudCore #45: the second time derivative of the pose). For a translating wall that is right (the
oscillating piston improved), but for a rotating one it is not: the slip condition constrains the *normal* velocity of the
fluid relative to the *surface*, (u − w)·n = 0, and differentiating it along a fluid particle on the wall gives
∂p/∂n = −ρ n·a_eff (+ curvature terms) with a_eff = ∂w/∂t + (u·∇)w, the rate of change of the wall velocity *following the
fluid*, not the wall material. For a rigid motion w(x) = v + Ω(x − c): a_eff = a_material + Ω(u − w). A disc spinning about
its centre with the gas at rest has a_material = −ω²(x − c) (centripetal, along n) but a_eff = 0: its surface does not
move, and the slip wall does not drag the gas. Measured (B7c, gas at rest, ω = 2, t = 0.3): max |ρ − 1| 1.42 / 1.07 /
0.99 % and max |u| 4.8 / 2.4 / 1.1·10⁻³ for N = 100 / 200 / 400 (VK; EPD1 alike); with `SlipNoAcc` (the same operator,
acceleration dropped; `experiments/Boundary/disc_rotating_2d_noacc.jl`) 0 and 7·10⁻¹⁶. Fix proposal: pass Ω (or the
whole `RigidMotion`) to the operator and use a_eff = a + Ω(u − w) with the mirrored u; for pure translations nothing
changes.

### 2. `ExtrapolationBC` on CUDA in Float64

Probe `tools/probe_extrap1d.jl` (job 25114869, A30; the acoustic case, uniform data at the left end, t = 0.06, ghosts kept):

| left end | CPU | CUDA |
|---|---|---|
| `ExtrapolationBC(1)` | 1.000000000 everywhere | ghosts 1.00126, interior 1.00116 → 1.00100 over 8 particles |
| `ExtrapolationBC(0)` | 1.000000000 | 1.0000039 … 1.0000055 |
| `OutflowBC` | 1.000000000 | 1.000000000 |

On the 2-D/3-D free streams (uniform data everywhere, `ExtrapolationBC(1)` outflow) the GPU Float64 runs deviate by
3.9·10⁻⁴ (2-D VK), 7.9·10⁻⁵ (2-D EPD1), 9.6·10⁻⁵ / 1.2·10⁻⁴ (3-D) at the outflow, the Float32 runs on the same GPUs by
2.4·10⁻⁷, the CPU by 5·10⁻¹⁶ (GTX 1070 now, RTX A4000 yesterday: 3.98·10⁻⁴, identical). A fit of uniform data must
return the constant at every degree, so the device ghost values are wrong, more so at degree 1, and only in Float64:
a precision-dependent path of the device fit (*guess*: the fit's conditioning/regularisation or degree selection, or a
Float32 constant in the Float64 device path). It probably also explains the earlier "single-precision effect on CUDA in
Float64" and why Float64 GPU runs drifted from the CPU faster than Float32 ones (wedge, first report). `MirrorBC` on the
GPU (discs, channel piston: 2–5·10⁻⁷ vs the CPU) is not affected.

### 3. Static curved walls are first order (curvature terms of the mirror)

B13: a steady potential vortex u_θ = Γ/r between static slip walls at r = 0.5 and 1 (exact Euler solution). Unlimited
MUSCL3: L1(ρ) 1.18 / 0.62 / 0.35 / 0.17·10⁻² (N = 50 … 400, orders 0.9 / 0.8 / 1.1), near-wall max |Δu_θ| order ~0.7. The
even mirror imposes ∂p/∂n = 0 and ∂u_t/∂n = 0, while a flow along a wall of curvature κ needs ∂p/∂n = ρ u_t² κ and (for
irrotational flow) ∂u_t/∂n = −κu_t. With the pressure term added (`tools/patches/annulus_curv_slip.jl`, circles about the
origin only): L1(ρ) 0.54 / 0.24 / 0.087 / 0.030·10⁻² (orders 1.1 / 1.5 / 1.5), 5.5× smaller at 400²; the near-wall
u_θ error stays at order ~0.75 (the tangential-velocity term, not patched). #45 noted that curvature is not covered;
this quantifies it. Fix proposal: give `WallPoint` the wall curvature (the shapes know it: balls, and the SDF's Hessian in
general) and apply the curvature-corrected symmetry (Dadone & Grossman) in `SlipWall`.

### 4. A particle still starts on the corner of a moving face and a static wall

The jitter clearance of #45 works away from corners, but in the channel piston one interior particle sits where the piston
face meets the top or bottom wall at every resolution (0.07 h / 0.00 h / 0.20 h from the face at 150 × 25 / 300 × 50 /
600 × 100, on the wall); it is covered at the first step and triggers the sweep warning "… moved more than 0.25 spacings in
one step" (B5, B11). Minor: one particle, removed at the first sweep.

### 5. Notes

- B8 (3-D shock reflection): the transverse velocity of 1.5–2.6 % sits at the shock front and is as large in the interior
  (1.5–2.6 %) as at the faces and edges, so the criterion (max ≤ 1 % of c₀) measures shock noise of the jittered 3-D cloud;
  the walls no longer add to it (before the fix: 8.6–9.1 % at the edges).
- B4b with EPD1: the error stays at ~1 % of the (10⁻⁴) amplitude at 2400 particles, in the bulk as near the face: MOOD's
  plateau test reacts to perturbations of 10⁻⁴ of the background state; not a wall issue.
- `piston_channel_2d` warns that tag 2 has no boundary particle: since the corner fix, the corner ghosts carry the tag of
  their own face, so the box's right face (behind the piston) has no ghost (config nit).

## GPU vs CPU (static and moving boundaries)

| case (Float64) | GPU | max \|Δρ\| VK / EPD1 | mean \|Δρ\| VK / EPD1 |
|---|---|---|---|
| translating disc | GTX 1070 | 4.8·10⁻⁷ / 1.1·10⁻³ | 1.2·10⁻⁸ / 2.7·10⁻⁶ |
| rotating disc | GTX 1070 | 2.4·10⁻⁷ / 5.8·10⁻⁴ | 3.2·10⁻⁹ / 2.9·10⁻⁶ |
| channel piston | GTX 1070 | 2.2·10⁻⁶ / 3.9·10⁻² | 1.7·10⁻⁷ / 8.9·10⁻⁴ |
| static disc | GTX 1070 | 6.3·10⁻⁷ / 1.1·10⁻³ | 1.4·10⁻⁸ / 3.7·10⁻⁶ |
| wedge (`ExtrapolationBC` outflow) | GTX 1070 | 7.7·10⁻³ / 8.9·10⁻³ | 1.1·10⁻³ / 1.0·10⁻³ |
| free stream 2-D / 3-D (`ExtrapolationBC` outflow) | GTX 1070 | 1.4·10⁻⁴ / 2.9·10⁻⁵, 3.5·10⁻⁵ / 4.3·10⁻⁵ | finding 2 |

VK (no discrete switches) agrees to 10⁻⁷–10⁻⁶ wherever the outflow is not an `ExtrapolationBC`; EPD1 differs by MOOD order
flips (single particles up to 4·10⁻², means 10⁻⁶–10⁻³). The pointwise criterion of the first report (10⁻⁶) passes for VK on
the discs and fails elsewhere for these reasons; Float32 clouds differ from Float64 ones (jitter drawn in Float32) and are
judged by finding 2's free streams.

## Runs and jobs

- Local CPU (Float64, `env_bnd` on `vendor/`): the whole suite in `data/bnd2` (1-D all N; 2-D up to 600 × 100 / 400 × 400 /
  400 × 240; 3-D 60 × 12 × 12; B11; B12 up to 400 × 120; B13 all; B14 10 × 100; B16 40³, 60³; B15 240 × 80 in
  `data/bnd2_cpu15`), diagnostics `disc_rotating_2d_noacc`, `annulus_vortex_2d_curv`.
- Cluster: 25111513, 25111527 (3-D 120 on the CPU partition), 25112018, 25112019 (B14 20 × 200, 40 × 400), 25114869
  (2b probe, A30), 25114870–25114879 (GPU comparisons, GTX 1070), 25114882 (B15 new walls 240 × 80, GTX 1070). Failed with
  CUDA initialisation errors on GTX 1070 nodes and resubmitted on A30: 25117312 (3-D 120 on CUDA), 25117313 (B12 800 × 240),
  25117315 (B15 old walls 240 × 80), pending at the time of writing, as are 25114884 / 25114886 (B15 480 × 160): left out.
  Earlier submissions with `gputype=a4000` waited for hours and were cancelled.
