# Fixes for the boundary retest (2026-11-13): verification

Fixes for the findings of `reports/2026-11-13-boundary-retest.md`, checked with the tests of that report (local CPU and
the cluster's GPUs).

| | |
|---|---|
| Code | HyperCloudCore `claude/retest-fixes` (on main_dev e60b0fb: d916089 exact square root in the fits' Cholesky factorisation, 025b0df spin and curvature in `WallPoint` + corner particle, 888a0c4 slim `place_ghosts!` parameters, b965b3f finite-difference curvature without kinks), HyperCloud `claude/walls-retest` (on main_dev e7c38cc: 15277eb slip-wall pressure from the normal momentum along the wall, f445ff1 Galilean-invariant curvature correction and log-linear ghost pressure, 1a93ee4 bounded tangential correction); later Core commit 08ad910 (three-step kink test of user-shape curvature). PRs: HyperCloudCore #46, HyperCloud #21 |
| Environments | `env_rt` / `env_rt_cuda`: both packages from `vendor_rt/` (working-tree copies of the two branches, untracked like `vendor/`; `vendor_rt/*/COMMIT`) |
| Runs | local CPU (12 threads, Float64); cluster: CUDA jobs listed below (V100, A30, GTX 1070) |

**Verdict: PASS for the four findings; one criterion of the suite misses narrowly (B5 EPD1 transverse velocity, see
below); the cluster-size cases were not rerun.**

## The findings

### 1. Rotating walls (regression of #20): fixed

`WallPoint` now carries the piece's spin Ω and the Hessian H of the signed distance at the wall point (the curvature).
HyperCloud's `SlipWall` takes the normal momentum of the fluid along the wall, ∂p/∂n = −ρ (n·a + 2 n·Ω(u − w) −
u_t·H u_t), not the material acceleration alone: for a disc spinning about its centre the three terms cancel. B7c (gas at
rest around the disc, ω = 2, t = 0.3): max |ρ − 1| = 0 and max |u| ≤ 1.3·10⁻¹⁵ for N = 100 / 200 / 400, both methods (with
#20: 1.4 / 1.1 / 1.0 %).

### 2. `ExtrapolationBC` on CUDA in Float64: fixed, and it was not the boundary condition

Dissection probe `tools/probe_extrap_dev.jl` (one call of the condition on uniform data, CPU vs CUDA, and a debug kernel of
the fit): before the fix the constant fit of exact ones gave 1 ± 2·10⁻⁶ (degree 0) and 1 ± 9·10⁻⁵ (degree 1) on CUDA in
Float64, on a V100 (job 25120815) and an A30 (25120817); Float32 was right. Cause: StaticArrays' unrolled Cholesky
factorisation takes `Base.FastMath.sqrt_fast`, which the CUDA compiler turns into an approximate square root
(`rcp.approx(rsqrt.approx)`, single-precision accurate) also in Float64 — so **every MLS fit on an NVIDIA GPU** (gradients,
weights, volumes, ghost fits) carried errors of 10⁻⁷–10⁻⁶ in Float64. On the CPU both roots are exact. HyperCloudCore now
factorises the moment matrices itself with `sqrt`. After the fix (25120949 V100, 25120950 A30): ghosts 1 ± 10⁻¹⁴ on CUDA.

The report's checks, GPU (CUDA, Float64) against the CPU (Float64), max |Δρ| relative:

| case | report (main_dev) | fix | GPU / job |
|---|---|---|---|
| 1-D acoustic probe (`probe_extrap1d.jl`), `ExtrapolationBC(1)` ghosts | 1.00126 (exact 1) | 1.000000000 | V100 / 25121026 |
| free stream 2-D 200 × 50, VK / EPD1 | 1.4·10⁻⁴ / 2.9·10⁻⁵ (GTX 1070) | 0 / 0 | V100 / 25121027 |
| free stream 3-D 60 × 12 × 12, VK / EPD1 | 3.5·10⁻⁵ / 4.3·10⁻⁵ | 0 / 0 | V100 / 25121028 |
| wedge 300 × 150, VK / EPD1 | 7.7·10⁻³ / 8.9·10⁻³ (at 400 × 240) | 2.5·10⁻¹³ / 1.3·10⁻¹³ | V100 / 25121029 |
| translating disc 200², VK / EPD1 | 4.8·10⁻⁷ / 1.1·10⁻³ | 7.8·10⁻¹⁶ / 8.9·10⁻¹⁶ | 25122728 |
| rotating disc 200², VK / EPD1 | 2.4·10⁻⁷ / 5.8·10⁻⁴ | 0 / 0 | A30 / 25123870 (final code) |
| static disc 200², VK / EPD1 | 6.3·10⁻⁷ / 1.1·10⁻³ | 5.6·10⁻¹⁶ / 1.0·10⁻¹⁵ | 25122730 |
| static ball 3-D 40³, VK | – | 4.4·10⁻¹⁶ | 25122732 |
| moving ball 3-D 40³, VK | – (not run on a GPU) | 9.5·10⁻¹⁵ | GTX 1070 / 25123872 (final code) |

EPD1 now agrees with the CPU as well (no MOOD order flips once the fits have the same precision). The moving 3-D ball first
failed on a GTX 1070 (25122731: "kernel invocation uses too much parameter memory, 5.06 KiB > 4 KiB" in `place_ghosts!`, a
full motion per boundary tag since #45); fixed in 888a0c4, verified on a GTX 1070 (25123257, 25123872) and an A30.

### 3. Static curved walls: second order in the pressure, about eight times smaller velocity errors

The slip wall's ghost now takes ∂p/∂n from the curvature (log-linear extrapolation, exponent bounded to ±1/2), an
isentropic density and the tangential velocity of a flow that is irrotational in the lab frame, corrected relative to the
wall (Dadone & Grossman; Galilean invariant). B13 (potential vortex between static circles, unlimited MUSCL3):

| N | L1(ρ), report | L1(ρ), fix | near-wall max \|Δu_θ\|, fix |
|---|---|---|---|
| 50 | 1.18·10⁻² | 1.62·10⁻³ | 1.39·10⁻² |
| 100 | 6.2·10⁻³ | 6.79·10⁻⁴ | 7.71·10⁻³ |
| 200 | 3.5·10⁻³ | 2.11·10⁻⁴ | 3.70·10⁻³ |

L1(ρ) orders 1.25 / 1.68 (report 0.9 / 0.8), near-wall u_θ orders 0.85 / 1.06 (report ~0.7; the even mirror at N = 200:
3.0·10⁻² with the report's pressure patch alone). At the operator level (the exact vortex next to static, translating and
spinning circles) the ghost error is second order in the wall distance in every case.

### 4. Particle on the corner of a moving face and a static wall: fixed

No interior particle starts closer than 0.8 h to the piston face (150 × 25 / 300 × 50 / 600 × 100; the report: 0.07 /
0.00 / 0.20 h): such a point becomes one of the piston's ghosts, also when it was snapped onto the wall.

## The rest of the suite (local CPU, Float64, `env_rt`)

| test | result |
|---|---|
| B1, B2, B3, B4a, B4b, B6, B9, B11 | PASS (all criteria; B4b oscillating piston 2.3 / 0.51 / 0.63 / 0.18 % as in the report) |
| B5 channel piston | VK PASS; **EPD1: transverse velocity 1.04 % of c₀ (criterion 1 %; parent run 0.87 %)**, all other criteria PASS. The maximum sits at the shock front 14 h from the walls (interior shock noise, as noted for B8 in the report); VK differs from the parent's run by 1.8·10⁻⁴, EPD1 by MOOD flips at the shock (3·10⁻²). The independent re-review found these runs bitwise identical across the slip-wall commits, so the change comes from the Core commits (025b0df / d916089); the exact cause is not pinned down (candidate: the corner fix changes the initial cloud at the piston corners) |
| B7 discs | translating / static PASS, rotating at rest exact (above) |
| B10 free streams | PASS at the run resolutions (2-D up to 400 × 100, 3-D 60 × 12 × 12); 3-D 120 not run |
| B12 shock reflection in a channel | PASS at 200 × 60 / 400 × 120; 800 × 240 not run |
| B13 | above |
| B14 BGK Stokes layer | only 10 × 100 run (6.1 % / 14 % as in the report there); the finest resolution not rerun |
| B16 3-D ball translating vs static | PASS: 5.3·10⁻² → 3.0·10⁻² (40³ → 60³; report 6.5 → 2.7 %) |
| B15, 3-D at 120 / 240 | not rerun |

New cases of the independent review (`reviews/` of the packages): a disc translating with a uniform flow (X1) and the same
disc also spinning (X4) keep the uniform state to 10⁻¹³; impulsive Mach 2 flow past the static disc (X5, 200²) stays
positive (min p 2.3·10⁻² VK, 1.3·10⁻³ EPD1; main_dev 2.7·10⁻² / 3.8·10⁻² at 200², but EPD1 on main_dev also drops to 9.7·10⁻⁴ at 400², the fix 5.4·10⁻⁴). Two independent A2 reviews of the fixes are in the packages (`reviews/888a0c4.md`, `reviews/b965b3f.md`); their findings are fixed.

## Runs and jobs

Local: `data` not kept (job directory of the session). Cluster: probes 25120815, 25120817 (before), 25120949, 25120950,
25121026 (after); comparisons 25121027–25121029, 25122728–25122732, 25123201, 25123256, 25123257, 25123870, 25123872;
failed: 25122731 (parameter memory, fixed), 25120792/93 (probe script error). Cancelled: 25121030, 25121063–65,
25121920–27 (superseded), 25120781 (pending for hours).
