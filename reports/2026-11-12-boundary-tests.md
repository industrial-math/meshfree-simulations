# Boundary tests of HyperCloudCore / HyperCloud main_dev (2026-11-12)

Physical tests of the new boundary handling before its release: shape (signed-distance) domains, `MirrorBC` /
`ExtrapolationBC` ghost fits, moving rigid pieces (`Moving`, `translating`, `rotating`, the sweep), and HyperCloud's wall
operators `SlipWall` (Euler, BGK) and `DiffuseWall` (BGK).

| | |
|---|---|
| Code | HyperCloudCore main_dev `2f0b2bc` (#44), HyperCloud main_dev `5831ada` (#19), pinned in the new environments `env_bnd` (CPU) and `env_bnd_cuda` (CUDA) through the public GitHub mirrors (same commits as Forgejo; the Forgejo repos are private, so the cluster could not install from there) |
| Tests | `experiments/Boundary/*.jl` (configs with exact solutions), `tools/boundary_check.jl` (measures and pass criteria), `cluster/run_bnd.sh` + `cluster/queues/2026-11-12-boundary.txt` |
| Runs | local CPU (12 threads, Float64): all 1-D and 2-D cases, 3-D at 60 × 12 × 12; cluster: CUDA (Float64 and Float32) and 3-D (jobs listed below) |
| Methods | RK2MUSCL2(VK,AR,MLS2), RK3MUSCL3(EPD1,AR,MLS2), RK3MUSCL3(EPD2,AR,MLS2) (1-D) of `experiments/methods_review.jl`; unlimited RK2/RK3 MUSCL for the smooth cases; ARS222MUSCL2(VK/EPD2) for BGK. Jittered clouds (0.2), R = 2.5 |

**Verdict: FAIL** — the wall treatment is accurate and converges where walls are planar or curved and run along the
whole domain (1-D everywhere, 2-D channel piston, wedge, discs, moving and rotating bodies, BGK walls), but three defects
should be fixed before a release:

1. **Slip walls corrupt the flow at the corners and edges where they meet other boundaries** (inflow, outflow, other
   walls). A uniform flow along slip walls is not preserved; with an `ExtrapolationBC` outflow it blows up
   (2-D 400 × 100: p = −3.6·10²⁴ at t = 0.37). Cause confirmed: the ghosts behind a box edge carry the corner normal
   (diagonal), and `SlipWall` reflects the velocity about it, which turns a velocity along the wall into the wall.
2. **Moving pieces do not run on GPUs**: the sweep's neighbour search on its host copy is launched on the device backend
   (`ArgumentError: a kernel argument of type Vector{…} is not resident on CUDABackend`). Also on CUDA, a 1-D
   `ExtrapolationBC` outflow drives the next particle away from uniform data (+12 % by t = 0.6), the CPU stays exact (2b).
3. **Shape strings with an anonymous function** (`Tagged(shape, t -> t + 4)`, as in the Core docs) fail with a world-age
   `MethodError`.

Smaller findings: jittered points within 0.01 h of a moving piece at t = 0 (4), a first-order error next to accelerating
walls (5, guess: the even pressure mirror), Float32 with VK grows at an outflow corner (6), and GPU Float64 runs differ
from CPU runs more than Float32 runs do (7).

## Pass criteria (fixed before the runs)

| Test | Pass if (finest resolution) |
|---|---|
| shock problems (B1, B2, B5, B8, B9) | plateau ρ, p within 1 % (2-D/3-D 2 %, BGK 1.5 %); plateau velocity within 1 % of c₂; shock within 2 h; L1(ρ) order ≥ 0.6 between the two finest N; 1-D mass change ≤ 1e-3 (closed tube; B1: against the inflow ρu t); 2-D/3-D transverse velocity ≤ 1 % of c₀ |
| B3 rarefaction | tail state within 1 %; L1 order ≥ 0.6 (mass change reported: the sweep's insertions interpolate by design) |
| B4a acoustics, static wall | L1 order ≥ 1.5 (B4b moving wall: reported) |
| B6 wedge | post-shock ρ, p within 2 %; shock angle within 1°; mean normal velocity at the ramp ≤ 2 % of \|u\| |
| B7 discs | static vs translating difference (disc frame) decreases with N and < 5 % of the perturbation; rotating disc: gas at rest to 1e-10 |
| B10 free stream | max deviation from the uniform state ≤ 1e-6 |
| GPU vs CPU | max pointwise \|Δρ\|, \|Δp\| ≤ 1e-6 (Float64), ≤ 1e-2 (Float32) |

One measurement was corrected after the first look, without touching the thresholds: the B6 post-shock region first
reached the top outflow boundary where the shock leaves the domain (−0.5 % there); it now lies between ramp and shock
away from it (x ∈ [0.45, 0.7], y < 0.4).

## Results

### Summary of the runs

| Test | What | Result |
|---|---|---|
| B1 `wall_reflection_1d` | 1-D shock reflection, static slip wall, N = 100 … 1600 | **PASS** (3 methods): plateau exact to 4 digits, shock 0.3–0.6 h, L1 order 0.8–0.9, mass vs inflow −2…−4·10⁻⁴ |
| B2 `piston_1d` | 1-D piston driven in at 0.5, N = 150 … 2400 | **PASS**: ρ 1.4899 / u −0.5000 / p 1.7603 exact, shock 0.15–0.33 h, L1 order 1.0–1.1, closed-tube mass −1.1…−1.5·10⁻⁴ |
| B3 `receding_piston_1d` | 1-D piston pulled out (rarefaction, sweep inserts) | **PASS**: tail state exact to 4 digits, L1 order 1.4–1.7; mass change (reported) ±10⁻⁴ … 10⁻³, not monotone in N, 4·10⁻⁶ … 10⁻⁴ at N = 1600 |
| B4a `acoustic_wall_1d` | acoustic pulse (ε = 10⁻⁶) on a static slip wall | **PASS**: L1 order 2.0 (MUSCL2), 1.7–2.1 (MUSCL3); the wall keeps second order |
| B4b `oscillating_piston_1d` | sound radiated by an oscillating piston (amplitude ≪ h) | reported: first order next to the face (5.9 / 3.1 / 1.6 / 0.48 % of the wave amplitude for N = 300 … 2400), not growing in time; finding 5 |
| B5 `piston_channel_2d` | moving piston face in a 2-D slip channel, up to 600 × 100 | **PASS**: plateau within 0.02 %, shock 0.2–0.3 h, L1 order 1.0; transverse velocity 0.7–0.9 % of c₀ at the shock in the wall rows (bulk 1.8·10⁻³ and converging) |
| B6 `wedge_2d` | Mach 2, 15° ramp, up to 400 × 240 | **PASS**: post-shock ρ, p within 0.03 %, flow angle 15.00°, shock angle 45.30° (exact 45.34°), ramp normal velocity 10⁻⁵ of \|u\|; but corner disturbances (finding 1): p = 3.45 (exact 2.19) at the ramp/outflow corner, ρ = 1.247 (exact 1.4) at the inflow corner, convected out of the domain |
| B7 `disc_*_2d` | disc static in a flow vs translating through gas at rest; rotating disc | **PASS**: Galilean difference 2.2·10⁻² → 8.6·10⁻³ → 5.0·10⁻³ (VK, N = 100/200/400; EPD1 alike); rotating disc keeps the gas at rest to 1.2·10⁻¹⁵ |
| B8 `wall_reflection_3d` | 3-D shock reflection, slip side walls, 60 / 120 per unit 0.6 | plateau within 0.24 %, shock 0.0–0.4 h, L1 order 1.08: **PASS**; transverse velocity 8.6–9.1 % of c₀ (edges, finding 1): **FAIL**; 240 × 48 × 48 left out (on the A4000 out of memory, A100 rerun pending) |
| B9 `bgk_wall_reflection_1d` | BGK (τ = 10⁻⁴) specular and diffuse walls vs Euler | **PASS**: plateau exact to 4 digits for VK, EPD2 and the isothermal diffuse wall, mass −4…−8·10⁻⁴ at N = 800 |
| B10 `freestream_2d/3d` | uniform flow along slip walls, inflow/outflow | **FAIL** everywhere: max deviation 3.8 … 160 (2-D), 9.7 … 11 (3-D), every particle disturbed; VK 400 × 100 blows up |
| GPU | CUDA Float64/Float32 vs CPU | static boundaries consistent with the CPU (below); **moving pieces crash** (finding 2); **1-D `ExtrapolationBC` drifts on CUDA** (finding 2b) |

`tools/boundary_check.jl` over everything: 113 PASS, 33 FAIL (B10: 10, B8: 4, GPU pointwise: 19, of which the reasons
are discussed below).

## Findings

### 1. Slip-wall ghosts behind corners and edges rotate the velocity (blocker)

Ghosts outside two faces of a box (behind an edge or corner) take the corner normal from the shape's signed distance
(the normal points to the edge, here at 45°) and the tag of the face they lie farther outside of. `SlipWall` reflects the
mirrored velocity about that normal, `u' = u − 2(u·n)n`, which is the right reflection for neither face: behind the corner
of a floor with an inflow face, `u = (1, 0)` becomes `(0, −1)`, a full-speed jet into the floor (dumped from a run with the
ghosts kept: velocities (0.012, −1.000), (0.522, −0.853), (0.801, −0.598) on the ghosts at (−0.02, −0.02), (−0.011, −0.020),
(−0.010, −0.030)).

- Free stream along slip walls (B10, exact solution: the uniform state): after t = 0.05 ρ = 1.2 at the outflow corner,
  at t = 0.5 the whole channel is disturbed. With an `ExtrapolationBC(1)` outflow the disturbance grows: ρ ≈ 4 along the
  top wall at 100 × 25, blow-up (p = −3.6·10²⁴, dt collapse at t = 0.37) at 400 × 100 with VK; with `OutflowBC` it stays
  at the corner (ρ = 1.28) but still disturbs 85–100 % of the particles beyond 10⁻³.
- 3-D (B8, B10): transverse velocity 9 % of c₀ along the inflow edges, ρ = 0.92 at the edge in a uniform region.
- Wedge (B6): p +57 % at the ramp/outflow corner, ρ −11 % at the inflow corner.
- **Confirmed** with the diagnostic patch `tools/patches/box_slip_wall.jl` (`BoxSlip`: the same slip operator with the
  normal snapped to the face's axis): the free stream is preserved exactly (2-D 100 × 25 and 400 × 100, 3-D 60 × 12 × 12,
  VK and EPD1: ρ = p = 1 to all printed digits, zero mass change; also on the GPU), the 3-D edge dip disappears
  (min ρ 0.919 → 1.000, L1 3.6 → 2.9·10⁻⁴); config `freestream_2d_boxslip`.
- Fix proposal (Core and/or HyperCloud): a ghost should be reflected in the face whose tag it carries: give `WallPoint` the
  normal of the tagged face for ghosts behind convex edges/corners (the corner normal is still right for the mirror
  *point* of a point reflection, but not for the operator), or let the shape return per-tag face normals. Between two
  slip walls the consistent ghost is the double reflection (both normal components reversed). The patch is only valid for
  axis-aligned walls; at the wedge's ramp/outflow corner the ramp normal would be needed.

### 2. Moving pieces crash on CUDA (blocker for GPU use)

Every run with a `Moving` piece on `KABackend(CUDABackend())` stops at the first sweep (channel piston, translating disc,
rotating disc; jobs 25101090, 25101093, 25101094):
`ArgumentError: a kernel argument of type Vector{SVector{2, Float64}} is not resident on CUDABackend` from
`_wrap_position!` ← `NeighborData` (NeighborLogic.jl:241) ← `_sweep_round!` (MovingBoundaries.jl:407, `hg.neighbor(hg)`)
← `sweep_boundaries!` (MovingBoundaries.jl:210). The sweep works on a host copy (`hg`), but its neighbour search launches
with the session backend. *Guess:* the host-copy passes need the host backend that the adaptivity's host copy uses.

### 2b. 1-D `ExtrapolationBC` drifts on CUDA

B4a on an RTX A4000 in Float64 (job 25102777): the first particle next to the left outflow (`ExtrapolationBC(1)`, where the
data are uniform: the pulse never gets there) grows ρ = 1.0012 / 1.0045 / 1.028 / 1.120 at t = 0.06 / 0.12 / 0.3 / 0.6;
the CPU keeps 1.0000000000 (Polyester and KernelAbstractions CPU backends both). A fit of uniform data must return the
constant, so the device ghost states are wrong. The 2-D outflows with `ExtrapolationBC(1)` on the GPU did not show it
(uniform free stream with `BoxSlip` exact on the A4000 in Float64), so it seems 1-D specific; not isolated further here
*[Corrected 2026-11-13: that free stream was not exact; I had read the 4-digit minimum of the run summary. Measured
directly it deviates by 4·10⁻⁴ at its `ExtrapolationBC` outflow in Float64 (2·10⁻⁷ in Float32), so 2b affects 2-D and
3-D as well; see reports/2026-11-13-boundary-retest.md, finding 2.]*
(no GPU in the container).

### 3. Shape strings with an anonymous function fail (world age)

`:Grid_shape => "intersect(Tagged(Cuboid(...), t -> t), ...)"` gives
`MethodError: no method matching (::var"#64#65")(::Int64) … method too new to be called from this world context`:
`build_domain(::Val{:shape})` evaluates the string with `Core.eval(Main, …)` and then calls the new closure (the tag
function) from the builder's older world. The Core docs' Mach 3 step uses exactly this form (`Tagged(..., t -> t + 4)`,
there as an instance, which works); in a string, which the docs recommend for hashing, it fails. Fix: continue the build
after the eval with `Base.invokelatest`, or call tag functions through it. The tests avoid lambdas in strings.

### 4. Jittered particles start inside the clearance of moving pieces

With jitter 0.2, 4 / 10 / 17 interior particles (N = 100 / 200 / 400) lie within h/4 of the moving disc at t = 0, the
closest at 0.008 h; without jitter the minimum is 0.50–0.53 h, as documented. The point generator reflects jittered points
back inside but does not apply the half-spacing clearance of moving pieces to them. They are removed at the first sweep
(with their content) and trigger the warning "1 interior particle(s) were inside a moving piece … the piece moved more than
0.25 spacings in one step", which blames the time step (the disc moved 0.02 spacings per step).

### 5. First-order error next to accelerating walls (guess: the pressure mirror)

B4b: a piston oscillating with an amplitude far below a spacing (ghosts barely move) radiates the right wave, but the error
next to the face is first order (5.9 / 3.1 / 1.6 / 0.48 % of the amplitude) and constant in time; it leaks into the bulk
(L1 orders erratic, 0.1 … 3.5). The static wall (B4a) is second order, the constant-speed piston (B2) exact. *Guess:*
`SlipWall` mirrors the pressure evenly, i.e. imposes ∂p/∂n = 0, while the momentum equation at an accelerating wall needs
∂p/∂n = −ρ n·dw/dt; the estimate 2ρ|ẇ|d ≈ 0.2 of the wave amplitude at N = 300 has the observed size (0.06). The same
argument predicts first order at curved static walls (∂p/∂n = ρu_t²/R there); the disc tests (B7) do not isolate it.
A curvature/acceleration-corrected mirror (p_g = p_m + 2d ρ(u_t²/R − n·ẇ)) would test it; `WallPoint` carries no wall
acceleration yet.

### 6. Float32 + VK grows at an outflow

B6 in Float32 with VK: normal until t = 0.6, then p = 17.3 near the top outflow at (0.93, 0.52) and L1 0.43 at t = 1.2
(Float32 EPD1 fine: L1 1.7·10⁻², post-shock state within 0.1 %). Identical on the CPU in Float32 (L1 0.4335, max p 17.264)
and on the GPU (0.4335, 17.266): not a kernel issue. Compare the earlier finding that VK is not positivity preserving in
Float32 (Simulations PR #19).

### 7. GPU vs CPU

| case | T | GPU | max \|Δρ\| | mean \|Δρ\| | note |
|---|---|---|---|---|---|
| wedge VK / EPD1 | Float32 | GTX 1070 | 1.07·10⁻² at t = 1.2 (5.7·10⁻⁶ at t = 0.12) | 1.5·10⁻⁴ | vs the CPU in Float32: 80 % of the particles bitwise identical at t = 0.12 |
| wedge VK / EPD1 | Float64 | GTX 1070 | 7.7·10⁻³ / 9.3·10⁻³ | 1.2·10⁻³ / 1.1·10⁻³ | physics identical to the CPU (post-shock −0.11 %, β 45.34°); but already 4·10⁻⁴ at t = 0.12 with only 6 % identical particles, more than Float32 |
| disc static VK / EPD1 | Float64 | A4000 | 6.3·10⁻⁷ / 1.1·10⁻³ | 1.4·10⁻⁸ / 3.7·10⁻⁶ | VK within the criterion; EPD1: MOOD order flips |
| 3-D reflection VK / EPD1 | Float64 | A30 / A4000 | 6.4·10⁻⁶ / 8.7·10⁻² | 9·10⁻⁷ / 1.3·10⁻³ | EPD1: MOOD flips at the shock |
| free stream with `BoxSlip` | Float64 / Float32 | A4000 | 4.0·10⁻⁴ / 2.4·10⁻⁷ (corrected 2026-11-13; first read as exact) | | the `ExtrapolationBC` outflow, see the retest report |
| moving pieces | both | A4000, GTX 1070 | crash | | finding 2 |
| acoustic 1-D | Float64 | A4000 | 0.12 at the outflow particle | | finding 2b |

Static boundaries (shapes, `MirrorBC`, `ExtrapolationBC` in 2-D/3-D, slip walls, curved walls) run on CUDA and agree with
the CPU: bitwise for most particles in Float32 early on, to round-off growth at shocks and to MOOD's discrete order
decisions otherwise; the physics measures agree to the printed digits. The pointwise criterion (10⁻⁶ in Float64) fails
for every shock problem with MOOD and for the broken free streams, which is round-off amplification rather than a kernel
defect; for Float32 the GPU and CPU clouds differ (the jitter is drawn in Float32), so Float32 is compared against the CPU
in Float32 (wedge) and by the physics measures. The Float64 wedge on the GTX 1070 drifts from the CPU faster than the Float32
run does (4·10⁻⁴ at t = 0.12), which fits the old note of a single-precision effect on CUDA in Float64; *[corrected 2026-11-13: the free stream on the A4000 does not rule anything out, it deviates by 4·10⁻⁴ in Float64;
the Float64 `ExtrapolationBC` on CUDA is the likely common cause, see the retest report.]*
The A100 probes (25102778, 25102779) were still pending and are left out.

## Not covered / left out

- 3-D 240 × 48 × 48 (out of memory on the 16 GB A4000, job 25101098; A100 rerun 25102759 pending).
- A100 precision probes 25102778 / 25102779 (pending).
- Moving pieces on the GPU (finding 2), oscillating piston at amplitudes of several spacings, BGK diffuse walls in 2-D
  (Couette / Stokes problem), steady flow around a cylinder (entropy error at a curved wall).

## Runs and jobs

- Local (container CPU, 12 threads, Float64, `env_bnd`): all configs of `experiments/Boundary` at the resolutions in their
  `varied` (3-D 60 × 12 × 12), the `BoxSlip` diagnostics, Float32 wedge on the CPU; data in `data/bnd`, `data/bnd_patch`,
  `data/bnd_cpu32` (not committed).
- Cluster (`env_bnd_cuda` / `env_bnd`, CPU backend on GPU nodes for 3-D): smoke tests 25101043 (failed: cluster Manifest
  lost by a sync, fixed), 25101050; queue `cluster/queues/2026-11-12-boundary.txt`: 25101090–25101100, resubmits
  25102758 (disc, A4000), 25102759 (3-D 240, A100, pending), precision probes 25102775, 25102777–25102779. GPU types:
  GTX 1070, RTX A4000, A30 (whatever the gpuidle partition gave unless `gputype` was set).

## Reproduce

```bash
# CPU, all tests at their resolutions (≈ 1.5 h in total; 3-D beyond 60 × 12 × 12 belongs on the cluster)
for c in wall_reflection_1d piston_1d receding_piston_1d acoustic_wall_1d oscillating_piston_1d bgk_wall_reflection_1d \
         piston_channel_2d wedge_2d disc_static_2d disc_moving_2d disc_rotating_2d freestream_2d; do
    SIM_BACKEND=cpu SIM_T=Float64 SIM_SAVE=data/bnd julia --project=env_bnd -t 12 tools/run_sim.jl $c
done
SIM_BACKEND=cpu SIM_T=Float64 SIM_SAVE=data/bnd SIM_VARY="Grid_Ns=[(60, 12, 12)]" julia --project=env_bnd -t 12 tools/run_sim.jl wall_reflection_3d
julia --project=env_bnd tools/boundary_check.jl data/bnd                       # BND_COMPARE=data/bnd_gpu for the GPU runs
# the corner diagnosis
SIM_BACKEND=cpu SIM_T=Float64 SIM_SAVE=data/bnd julia --project=env_bnd -t 12 tools/run_sim.jl freestream_2d_boxslip
# cluster (sync only with local Manifests in env_bnd*/: a sync replaces the cluster's)
slurm instantiate env_bnd env_bnd_cuda
bash cluster/queues/lib.sh cluster/queues/2026-11-12-boundary.txt cluster/queues/logs/2026-11-12-boundary.log
```
