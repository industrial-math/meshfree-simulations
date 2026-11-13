# Checks of the boundary tests (experiments/Boundary, reports/2026-11-12-boundary-tests.md): loads the stored runs, measures
# them against the exact solutions and prints, per test, a table per method and resolution and a PASS/FAIL line per
# criterion. The criteria were fixed before the runs (see the report); they are not tuned to the results.
#     julia --project=env_bnd tools/boundary_check.jl [SAVE_DIR] [TEST ...]       (SAVE_DIR default data/bnd)
# TEST: B1 … B15 (default: all; B11–B15 added 2026-11-13). With BND_COMPARE=<dir> the runs in <dir> (GPU) are compared
# with those in SAVE_DIR (CPU Float64) at the resolutions both have.
using Logging, Printf, Statistics
using HyperCloud, StaticArrays
global_logger(ConsoleLogger(stderr, Logging.Error))
const ROOT = abspath(joinpath(@__DIR__, ".."))
set_target_module!(Main); HyperCloud.CONFIG_ROOT_OVERWRITE[] = ROOT
const SAVE = length(ARGS) >= 1 ? ARGS[1] : "data/bnd"
const TESTS = length(ARGS) >= 2 ? ARGS[2:end] : ["B1", "B2", "B3", "B4a", "B4b", "B5", "B6", "B7", "B8", "B9", "B10", "B11", "B12", "B13", "B14", "B15", "B16"]
const γ = 1.4

const CONFIGS = Dict{String, Any}()
config_of(name) = get!(CONFIGS, name) do
    c = Base.include(Main, HyperCloud.resolve_config_path(Main, name))
    c isa Function && (c = Base.invokelatest(c))      # files that end with their config function (Mach3Step)
    c isa SimulationConfig ? c : Base.invokelatest(Main.get_config)
end
function params_of(name, method, Ns)
    c = config_of(name)
    p = HyperCloud.PDEStudioCore.assemble_params(c.shared, c.methods, Symbol(method))
    p[:Grid_Ns] = Tuple(Ns)
    haskey(ENV, "BND_T") && (p[:T] = ENV["BND_T"] == "Float32" ? Float32 : Float64)   # GPU runs in Float32
    return p
end
function load_run(name, method, Ns; save = SAVE)
    set_save_path!(isabspath(save) ? save : joinpath(ROOT, save))
    p = params_of(name, method, Ns)
    does_sim_data_exist(p, Val(:raw)) || return nothing, p
    return load_sim_data(p, :raw), p
end
exact_of(name, p) = Base.invokelatest(getfield(Main, config_of(name).reference), p)
ns_list(name) = (v = config_of(name).varied; haskey(v, :Grid_Ns) ? [Tuple(n) for n in v[:Grid_Ns]] : [(n,) for n in v[:Grid_Ns__1]])

prim(U) = (ρ = U[1]; u = SVector(ntuple(k -> U[k + 1] / ρ, length(U) - 2)); (ρ, u, (γ - 1) * (U[end] - ρ * sum(abs2, u) / 2)))
finished(d, p) = d !== nothing && d.t[end] >= p[:tmax] * (1 - 1e-6) && all(u -> all(isfinite, u), d.u[end]) &&
                 all(u -> prim(u)[1] > 0 && prim(u)[3] > 0, d.u[end])

# x-profile of the last snapshot: 1-D sorted points with trapezoid weights; D > 1 averages over the particles in x-bins
# of the nominal spacing (all other coordinates)
function xprofile(d, p; k = length(d.t))
    D = p[:PDE_D]
    xs = [q[1] for q in d.x[k]]
    if D == 1
        o = sortperm(xs); x = xs[o]; U = d.u[k][o]
        w = [i == 1 ? (x[2] - x[1]) / 2 : i == length(x) ? (x[end] - x[end-1]) / 2 : (x[i+1] - x[i-1]) / 2 for i in eachindex(x)]
        return x, U, w
    end
    lo, hi = p[:Grid_mins][1], p[:Grid_maxs][1]; nb = p[:Grid_Ns][1]
    s = [zero(d.u[k][1]) for _ in 1:nb]; n = zeros(Int, nb)
    for (q, u) in zip(d.x[k], d.u[k])
        b = clamp(1 + floor(Int, (q[1] - lo) / (hi - lo) * nb), 1, nb); s[b] += u; n[b] += 1
    end
    keep = findall(>(0), n)
    x = [lo + (b - 0.5) * (hi - lo) / nb for b in keep]
    return x, [s[b] / n[b] for b in keep], fill((hi - lo) / nb, length(keep))
end

l1rho(x, U, w, f, t, D) = sum(w[i] * abs(U[i][1] - f(SVector(x[i], ntuple(_ -> 0.0, D - 1)..., t))[1]) for i in eachindex(x))
function region_mean(x, U, lo, hi)
    idx = findall(xi -> lo < xi < hi, x)
    isempty(idx) && return (NaN, NaN, NaN, 0)
    P = [prim(U[i]) for i in idx]
    return (mean(first.(P)), mean(q -> q[2][1], P), mean(last.(P)), length(idx))
end
# crossing of the level (a + b)/2 in ρ nearest to x0
function crossing(x, U, level, x0)
    best, bx = Inf, NaN
    for i in 1:length(x) - 1
        r1, r2 = U[i][1] - level, U[i+1][1] - level
        r1 * r2 <= 0 || continue
        xc = r1 == r2 ? x[i] : x[i] + (x[i+1] - x[i]) * r1 / (r1 - r2)
        abs(xc - x0) < best && (best = abs(xc - x0); bx = xc)
    end
    return bx
end
order(e1, e2, n1, n2) = log(e1 / e2) / log(n2 / n1)

# -------------------------------------------------------------------------------------------------------------------
# reporting
# -------------------------------------------------------------------------------------------------------------------
const VERDICTS = Pair{String, Bool}[]
function verdict(test, what, ok::Bool, detail = "")
    push!(VERDICTS, "$test $what" => ok)
    @printf("  %-4s %-62s %s\n", ok ? "PASS" : "FAIL", what, detail)
end
header(t, s) = println("\n=== $t: $s")

# -------------------------------------------------------------------------------------------------------------------
# B1 / B2 / B5 / B8 / B9: shock problems with a planar exact solution
# -------------------------------------------------------------------------------------------------------------------
function shock_test(test, name, kind; tol_plateau = 0.01, mass = :closed)
    c = config_of(name)
    println("| method | N | finished | L1(ρ) | plateau ρ / u / p (exact) | shock x (exact) err/h | mass change | max |v⊥|/c₀ |")
    res = Dict{String, Vector{Any}}()
    for m in string.(c.defaults), Ns in ns_list(name)
        d, p = load_run(name, m, Ns)
        if !finished(d, p)
            println("| $m | $(join(Ns, "×")) | **no** | | | | | |"); push!(get!(res, m, []), (Ns, nothing)); continue
        end
        D = p[:PDE_D]; t = d.t[end]; f = exact_of(name, p)
        x, U, w = xprofile(d, p)
        h = (p[:Grid_maxs][1] - p[:Grid_mins][1]) / Ns[1]
        ρ₁, _, p₁ = prim(f(SVector(p[:Grid_mins][1] + 1e-9, ntuple(_ -> 0.0, D - 1)..., 0.0)))
        if kind == :wall
            xw = p[:wall_x]; ρ₂, u₂, p₂ = prim(f(SVector(xw - 1e-9, ntuple(_ -> 0.0, D - 1)..., t)))
            u₀ = prim(f(SVector(p[:Grid_mins][1] + 1e-9, ntuple(_ -> 0.0, D - 1)..., 0.0)))[2][1]
            xs_ex = xw - (HyperCloud.piston_state(ρ₁, p₁, u₀, γ)[3] - u₀) * t; xend = xw
        else
            w_p, xf = p[:piston_speed], p[:piston_face]; xend = xf - w_p * t
            ρ₂, u₂, p₂ = prim(f(SVector(xend - 1e-9, ntuple(_ -> 0.0, D - 1)..., t)))
            xs_ex = xf - HyperCloud.piston_state(ρ₁, p₁, w_p, γ)[3] * t
        end
        L1 = l1rho(x, U, w, f, t, D)
        pr = region_mean(x, U, xs_ex + 0.05, xend - 0.03)
        xs = crossing(x, U, (ρ₁ + ρ₂) / 2, xs_ex)
        dm = NaN
        if D == 1
            x0, U0, w0 = xprofile(d, p; k = 1)
            # mass on [0, end]: point values with trapezoid weights, plus the gaps between the walls and the outer points
            M(xv, Uv, wv, xe) = sum(wv[i] * Uv[i][1] for i in eachindex(xv)) + Uv[1][1] * (xv[1] - 0) + Uv[end][1] * (xe - xv[end])
            xe0 = kind == :wall ? xend : p[:piston_face]
            inflow = kind == :wall ? prim(U0[1])[1] * prim(U0[1])[2][1] * t : 0.0
            dm = (M(x, U, w, xend) - M(x0, U0, w0, xe0) - inflow) / M(x0, U0, w0, xe0)
        end
        vt = D == 1 ? NaN : maximum(u -> maximum(abs.(prim(u)[2][2:end])), d.u[end]) / sqrt(γ * p₁ / ρ₁)
        c₂ = sqrt(γ * p₂ / ρ₂)
        @printf("| %s | %s | yes | %.3e | %.4f / %.4f / %.4f (%.4f / %.4f / %.4f) | %.4f (%.4f) %.1f | %s | %s |\n", m, join(Ns, "×"),
                L1, pr[1], pr[2], pr[3], ρ₂, u₂[1], p₂, xs, xs_ex, abs(xs - xs_ex) / h, isnan(dm) ? "–" : @sprintf("%+.2e", dm),
                isnan(vt) ? "–" : @sprintf("%.2e", vt))
        push!(get!(res, m, []), (Ns, (; L1, ρ = pr[1], u = pr[2], p = pr[3], ρ₂, u₂ = u₂[1], p₂, c₂, xs, xs_ex, h, dm, vt)))
    end
    for (m, rows) in sort(collect(res))
        ok = [r for r in rows if r[2] !== nothing]
        verdict(test, "$m: all runs finished", length(ok) == length(rows))
        length(ok) >= 2 || continue
        (n1, a), (n2, b) = ok[end-1], ok[end]
        verdict(test, "$m: plateau ρ, p within $(round(100tol_plateau, digits = 1)) % at N = $(n2[1])",
                abs(b.ρ / b.ρ₂ - 1) <= tol_plateau && abs(b.p / b.p₂ - 1) <= tol_plateau,
                @sprintf("ρ %+.2f %%, p %+.2f %%", 100(b.ρ / b.ρ₂ - 1), 100(b.p / b.p₂ - 1)))
        verdict(test, "$m: plateau velocity within 1 % of c₂", abs(b.u - b.u₂) <= 0.01b.c₂, @sprintf("Δu = %+.4f", b.u - b.u₂))
        verdict(test, "$m: shock within 2 h at N = $(n2[1])", abs(b.xs - b.xs_ex) <= 2b.h, @sprintf("%.2f h", abs(b.xs - b.xs_ex) / b.h))
        o = order(a.L1, b.L1, n1[1], n2[1])
        verdict(test, "$m: L1(ρ) order ≥ 0.6 ($(n1[1]) → $(n2[1]))", o >= 0.6, @sprintf("%.2f", o))
        if !isnan(b.dm)
            verdict(test, "$m: |mass change| ≤ 1e-3 at N = $(n2[1])", abs(b.dm) <= 1e-3, @sprintf("%+.2e", b.dm))
        end
        if !isnan(b.vt)
            verdict(test, "$m: transverse velocity ≤ 1 % of c₀", b.vt <= 0.01, @sprintf("%.2e", b.vt))
        end
    end
end

# -------------------------------------------------------------------------------------------------------------------
# B3: rarefaction behind a receding piston
# -------------------------------------------------------------------------------------------------------------------
function rarefaction_test()
    name = "receding_piston_1d"; c = config_of(name)
    println("| method | N | L1(ρ) | tail ρ / u / p (exact) | mass change |")
    res = Dict{String, Vector{Any}}()
    for m in string.(c.defaults), Ns in ns_list(name)
        d, p = load_run(name, m, Ns)
        finished(d, p) || (println("| $m | $(Ns[1]) | **not finished** | | |"); push!(get!(res, m, []), (Ns, nothing)); continue)
        t = d.t[end]; f = exact_of(name, p); w_p, xf = p[:piston_speed], p[:piston_face]
        x, U, w = xprofile(d, p); xend = xf + w_p * t
        ρt, ut, pt = prim(f(SVector(xend - 1e-9, t)))
        ct = sqrt(γ * pt / ρt); xtail = xf + (w_p - ct) * t
        L1 = l1rho(x, U, w, f, t, 1)
        pr = region_mean(x, U, xtail + 0.03, xend - 0.03)
        x0, U0, w0 = xprofile(d, p; k = 1)
        M(xv, Uv, wv, xe) = sum(wv[i] * Uv[i][1] for i in eachindex(xv)) + Uv[1][1] * xv[1] + Uv[end][1] * (xe - xv[end])
        dm = M(x, U, w, xend) / M(x0, U0, w0, xf) - 1
        @printf("| %s | %d | %.3e | %.4f / %.4f / %.4f (%.4f / %.4f / %.4f) | %+.2e |\n", m, Ns[1], L1, pr[1], pr[2], pr[3], ρt, ut[1], pt, dm)
        push!(get!(res, m, []), (Ns, (; L1, ρ = pr[1], u = pr[2], p = pr[3], ρt, ut = ut[1], pt, ct, dm)))
    end
    for (m, rows) in sort(collect(res))
        ok = [r for r in rows if r[2] !== nothing]
        verdict("B3", "$m: all runs finished", length(ok) == length(rows))
        length(ok) >= 2 || continue
        (n1, a), (n2, b) = ok[end-1], ok[end]
        verdict("B3", "$m: tail state ρ, p within 1 % at N = $(n2[1])", abs(b.ρ / b.ρt - 1) <= 0.01 && abs(b.p / b.pt - 1) <= 0.01,
                @sprintf("ρ %+.2f %%, p %+.2f %%, Δu %+.4f", 100(b.ρ / b.ρt - 1), 100(b.p / b.pt - 1), b.u - b.ut))
        o = order(a.L1, b.L1, n1[1], n2[1])
        verdict("B3", "$m: L1(ρ) order ≥ 0.6 ($(n1[1]) → $(n2[1]))", o >= 0.6, @sprintf("%.2f", o))
        dms = [r[2].dm for r in ok]
        println(@sprintf("  info %s: mass change over N: %s (the sweep's insertions interpolate; reported, not a criterion)", m,
                         join((@sprintf("%+.2e", v) for v in dms), " / ")))
    end
end

# -------------------------------------------------------------------------------------------------------------------
# B4: smooth acoustics with a static wall (a) and an oscillating piston (b)
# -------------------------------------------------------------------------------------------------------------------
function acoustic_test(test, name, amp_key, min_order; behind_front = false)
    c = config_of(name)
    println("| method | N | max |p − p_ex| / amplitude | L1 / amplitude |")
    res = Dict{String, Vector{Any}}()
    for m in string.(c.defaults), Ns in ns_list(name)
        d, p = load_run(name, m, Ns)
        finished(d, p) || (println("| $m | $(Ns[1]) | **not finished** | |"); push!(get!(res, m, []), (Ns, nothing)); continue)
        t = d.t[end]; f = exact_of(name, p)
        amp = amp_key == :eps ? p[:IC_eps] : sqrt(γ) * p[:osc_a] * p[:osc_omega]
        x, U, w = xprofile(d, p)
        if behind_front     # the smooth part of the radiated wave: more than 0.1 behind its front
            keep = findall(xi -> xi > p[:piston_face] - sqrt(γ) * t + 0.1, x); x, U, w = x[keep], U[keep], w[keep]
        end
        e = [abs(prim(U[i])[3] - prim(f(SVector(x[i], t)))[3]) / amp for i in eachindex(x)]
        linf, l1 = maximum(e), sum(w .* e)
        @printf("| %s | %d | %.3e | %.3e |\n", m, Ns[1], linf, l1)
        push!(get!(res, m, []), (Ns, (; linf, l1)))
    end
    for (m, rows) in sort(collect(res))
        ok = [r for r in rows if r[2] !== nothing]
        verdict(test, "$m: all runs finished", length(ok) == length(rows))
        length(ok) >= 2 || continue
        (n1, a), (n2, b) = ok[end-1], ok[end]
        o1, oinf = order(a.l1, b.l1, n1[1], n2[1]), order(a.linf, b.linf, n1[1], n2[1])
        os = join((@sprintf("%.2f", order(ok[i][2].l1, ok[i+1][2].l1, ok[i][1][1], ok[i+1][1][1])) for i in 1:length(ok) - 1), ", ")
        if min_order === nothing
            println(@sprintf("  info %s: L1 orders %s, max-norm order %.2f at the finest pair (reported)", m, os, oinf))
        else
            verdict(test, "$m: L1 order ≥ $min_order ($(n1[1]) → $(n2[1]))", o1 >= min_order, "orders $os; max norm $(round(oinf, digits = 2))")
        end
    end
end

# -------------------------------------------------------------------------------------------------------------------
# B6: oblique shock at the wedge
# -------------------------------------------------------------------------------------------------------------------
function wedge_test()
    name = "wedge_2d"; c = config_of(name)
    println("| method | N | post-shock ρ / p / flow angle (exact) | shock angle β (exact) | ramp: mean / max |u·n|/|u| |")
    res = Dict{String, Vector{Any}}()
    for m in string.(c.defaults), Ns in ns_list(name)
        d, p = load_run(name, m, Ns)
        finished(d, p) || (println("| $m | $(join(Ns, "×")) | **not finished** | | |"); push!(get!(res, m, []), (Ns, nothing)); continue)
        θ = deg2rad(p[:wedge_angle]); xc = p[:wedge_x]; h = 1.0 / Ns[1]
        ρ₁, u₁, p₁ = prim(SVector(p[:IC_uL]...)); s = Main.bnd_oblique_shock(u₁[1] / sqrt(γ * p₁ / ρ₁), θ)
        X, Us = d.x[end], d.u[end]
        ramp_y(x) = (x - xc) * tan(θ); shock_y(x) = (x - xc) * tan(s.β)
        # between ramp and shock, away from the corner and from the top outflow, where the shock leaves the domain
        sel = [i for i in eachindex(X) if 0.45 < X[i][1] < 0.7 && X[i][2] < 0.4 && ramp_y(X[i][1]) + 0.03 < X[i][2] < shock_y(X[i][1]) - 0.04]
        P = [prim(Us[i]) for i in sel]
        ρ2, p2 = mean(first.(P)), mean(last.(P)); ang = mean(q -> atan(q[2][2], q[2][1]), P)
        # shock angle: in horizontal bands y ∈ [0.08, 0.32], the x where ρ crosses (ρ₁ + ρ₂)/2 nearest the exact shock
        pts = Tuple{Float64, Float64}[]
        for yb in 0.08:2h:0.32
            band = [i for i in eachindex(X) if abs(X[i][2] - yb) < h && X[i][1] > xc]
            length(band) < 10 && continue
            o = sortperm([X[i][1] for i in band]); xb = [X[band[j]][1] for j in o]
            # smooth along x over 3 points to damp the jitter
            rb = [mean(Us[band[o[max(1, j - 1)]]][1] + Us[band[o[j]]][1] + Us[band[o[min(end, j + 1)]]][1]) / 3 for j in eachindex(o)]
            xcr = crossing(xb, [SVector(r) for r in rb], ρ₁ * (1 + s.ρr) / 2, xc + yb / tan(s.β))
            isnan(xcr) || push!(pts, (xcr, yb))
        end
        xm, ym = mean(first.(pts)), mean(last.(pts))
        slope = sum((q[1] - xm) * (q[2] - ym) for q in pts) / sum((q[1] - xm)^2 for q in pts)
        βn = atan(slope)
        n = SVector(sin(θ), -cos(θ))
        wall = [i for i in eachindex(X) if 0.3 < X[i][1] < 0.9 && 0 <= X[i][2] - ramp_y(X[i][1]) < 1.5h * cos(θ)]
        un = [abs(sum(prim(Us[i])[2] .* n)) / sqrt(sum(abs2, prim(Us[i])[2])) for i in wall]
        @printf("| %s | %s | %.4f / %.4f / %.2f° (%.4f / %.4f / %.2f°) | %.2f° (%.2f°) | %.3e / %.3e |\n", m, join(Ns, "×"),
                ρ2, p2, rad2deg(ang), ρ₁ * s.ρr, p₁ * s.pr, rad2deg(θ), rad2deg(βn), rad2deg(s.β), mean(un), maximum(un))
        push!(get!(res, m, []), (Ns, (; ρ2, p2, ang, ρex = ρ₁ * s.ρr, pex = p₁ * s.pr, βn, β = s.β, θ, unm = mean(un), unx = maximum(un))))
    end
    for (m, rows) in sort(collect(res))
        ok = [r for r in rows if r[2] !== nothing]
        verdict("B6", "$m: all runs finished", length(ok) == length(rows))
        isempty(ok) && continue
        n2, b = ok[end]
        verdict("B6", "$m: post-shock ρ, p within 2 % at N = $(join(n2, "×"))", abs(b.ρ2 / b.ρex - 1) <= 0.02 && abs(b.p2 / b.pex - 1) <= 0.02,
                @sprintf("ρ %+.2f %%, p %+.2f %%, angle %+.2f°", 100(b.ρ2 / b.ρex - 1), 100(b.p2 / b.pex - 1), rad2deg(b.ang - b.θ)))
        verdict("B6", "$m: shock angle within 1°", abs(b.βn - b.β) <= deg2rad(1), @sprintf("%+.2f°", rad2deg(b.βn - b.β)))
        verdict("B6", "$m: mean normal velocity at the ramp ≤ 2 % of |u|", b.unm <= 0.02, @sprintf("mean %.2e, max %.2e", b.unm, b.unx))
    end
end

# -------------------------------------------------------------------------------------------------------------------
# B7: discs. Static vs translating (Galilean), rotating at rest
# -------------------------------------------------------------------------------------------------------------------
function polar_bins(d, centre; rmin = 0.15, rmax = 0.5, nr = 7, nφ = 36, k = length(d.t))
    s = zeros(nr, nφ, 2); n = zeros(Int, nr, nφ)
    for (q, u) in zip(d.x[k], d.u[k])
        r = hypot(q[1] - centre[1], q[2] - centre[2])
        (r < rmin || r >= rmax) && continue
        ir = 1 + floor(Int, (r - rmin) / (rmax - rmin) * nr); iφ = 1 + floor(Int, (atan(q[2] - centre[2], q[1] - centre[1]) + π) / 2π * nφ)
        iφ = clamp(iφ, 1, nφ)
        ρ, _, pp = prim(u); s[ir, iφ, 1] += ρ; s[ir, iφ, 2] += pp; n[ir, iφ] += 1
    end
    return s[:, :, 1] ./ max.(n, 1), s[:, :, 2] ./ max.(n, 1), n
end
function disc_test()
    println("| method | N | rel. difference static vs moving (ρ / p, disc frame, r ∈ [R, R+0.35]) | surface p: min / max static, moving |")
    res = Dict{String, Vector{Any}}()
    c = config_of("disc_static_2d")
    for m in string.(c.defaults), Ns in ns_list("disc_static_2d")
        ds, ps = load_run("disc_static_2d", m, Ns); dm, pm = load_run("disc_moving_2d", m, Ns)
        if !(finished(ds, ps) && finished(dm, pm))
            println("| $m | $(join(Ns, "×")) | **not finished** (static $(finished(ds, ps)), moving $(finished(dm, pm))) | |")
            push!(get!(res, m, []), (Ns, nothing)); continue
        end
        t = dm.t[end]
        ρa, pa, na = polar_bins(ds, (0.0, 0.0)); ρb, pb, nb = polar_bins(dm, (0.075 - 0.5t, 0.0))
        ok = (na .> 0) .& (nb .> 0)
        dρ = mean(abs.(ρa[ok] .- ρb[ok])) / (maximum(ρa[ok]) - minimum(ρa[ok]))
        dp = mean(abs.(pa[ok] .- pb[ok])) / (maximum(pa[ok]) - minimum(pa[ok]))
        sa = [pa[1, j] for j in 1:size(pa, 2) if na[1, j] > 0]; sb = [pb[1, j] for j in 1:size(pb, 2) if nb[1, j] > 0]
        @printf("| %s | %s | %.3e / %.3e | %.4f / %.4f, %.4f / %.4f |\n", m, join(Ns, "×"), dρ, dp, minimum(sa), maximum(sa), minimum(sb), maximum(sb))
        push!(get!(res, m, []), (Ns, (; dρ, dp)))
    end
    for (m, rows) in sort(collect(res))
        ok = [r for r in rows if r[2] !== nothing]
        verdict("B7", "$m: static and moving runs finished", length(ok) == length(rows))
        length(ok) >= 2 || continue
        dd = [max(r[2].dρ, r[2].dp) for r in ok]
        verdict("B7", "$m: Galilean difference decreases with N", all(diff(dd) .< 0), join((@sprintf("%.3e", v) for v in dd), " → "))
        verdict("B7", "$m: Galilean difference < 5 % of the perturbation at the finest N", dd[end] < 0.05, @sprintf("%.3e", dd[end]))
    end
    println("| method | N | rotating disc in a gas at rest: max |u| / max |ρ − 1| / max |p − 1| |")
    for m in string.(config_of("disc_rotating_2d").defaults), Ns in ns_list("disc_rotating_2d")
        d, p = load_run("disc_rotating_2d", m, Ns)
        finished(d, p) || (println("| $m | $(join(Ns, "×")) | **not finished** |"); verdict("B7", "$m $(join(Ns, "×")): rotating disc finished", false); continue)
        P = [prim(u) for u in d.u[end]]
        mu, mr, mp = maximum(q -> sqrt(sum(abs2, q[2])), P), maximum(q -> abs(q[1] - 1), P), maximum(q -> abs(q[3] - 1), P)
        @printf("| %s | %s | %.2e / %.2e / %.2e |\n", m, join(Ns, "×"), mu, mr, mp)
        verdict("B7", "$m $(join(Ns, "×")): rotating disc keeps the gas at rest (≤ 1e-10)", max(mu, mr, mp) <= 1e-10, @sprintf("%.2e", max(mu, mr, mp)))
    end
end

# -------------------------------------------------------------------------------------------------------------------
# B10: free-stream preservation
# -------------------------------------------------------------------------------------------------------------------
function freestream_test(name)
    c = config_of(name)
    println("| method | N | max deviation from the uniform state (where) | mean deviation | particles > 1e-3 |")
    for m in string.(c.defaults), Ns in ns_list(name)
        d, p = load_run(name, m, Ns)
        if d === nothing || d.t[end] < p[:tmax] * (1 - 1e-6)
            println("| $m | $(join(Ns, "×")) | **not finished** | | |"); verdict("B10", "$name $m $(join(Ns, "×")): finished", false); continue
        end
        U0 = SVector(p[:IC_uL]...)
        dev = [maximum(abs.(u .- U0)) for u in d.u[end]]
        i = argmax(dev)
        @printf("| %s | %s | %.3e at (%s) | %.3e | %d of %d |\n", m, join(Ns, "×"), dev[i], join((@sprintf("%.3f", v) for v in d.x[end][i]), ", "),
                mean(dev), count(>(1e-3), dev), length(dev))
        verdict("B10", "$name $m $(join(Ns, "×")): uniform flow preserved (max deviation ≤ 1e-6)", dev[i] <= 1e-6, @sprintf("%.2e", dev[i]))
    end
end

# -------------------------------------------------------------------------------------------------------------------
# GPU vs CPU: the same measures from two save paths
# -------------------------------------------------------------------------------------------------------------------
function compare_runs(other)
    header("GPU", "runs in $other against the CPU runs in $SAVE (final snapshot)")
    println("| config | method | N | T | max |Δρ| (relative) | max |Δp| | L1(ρ) CPU / other | particles CPU / other |")
    for name in ("piston_channel_2d", "wedge_2d", "disc_static_2d", "disc_moving_2d", "disc_rotating_2d", "freestream_2d",
                 "wall_reflection_3d", "freestream_3d"), m in string.(config_of(name).defaults), Ns in ns_list(name), T in (Float64, Float32)
        set_save_path!(joinpath(ROOT, other))
        p = params_of(name, m, Ns); p[:T] = T
        does_sim_data_exist(p, Val(:raw)) || continue
        dg = load_sim_data(p, :raw)
        dc, pc = load_run(name, m, Ns)
        if dc === nothing
            println("| $name | $m | $(join(Ns, "×")) | $T | no CPU run | | | |"); continue
        end
        okg = dg.t[end] >= p[:tmax] * (1 - 1e-6) && all(u -> all(isfinite, u), dg.u[end])
        if !okg
            println("| $name | $m | $(join(Ns, "×")) | $T | **not finished** (t = $(dg.t[end])) | | | |")
            verdict("GPU", "$name $m $(join(Ns, "×")) $T: finished", false); continue
        end
        same = length(dg.x[end]) == length(dc.x[end])
        Δρ, Δp = NaN, NaN
        # match particles by position (the device grid may store them in another order; Float32 positions agree with
        # Float64 to ~1e-7, and a Float32 cloud can have a few particles more or less from the snapping)
        key(q) = round.(Float64.(Tuple(q)); digits = 4)
        idx = Dict(key(q) => i for (i, q) in enumerate(dc.x[end]))
        pairs = [(i, get(idx, key(q), 0)) for (i, q) in enumerate(dg.x[end])]
        pairs = [pr for pr in pairs if pr[2] > 0]
        if length(pairs) >= 0.99 * length(dc.x[end])
            dρs = [abs(dg.u[end][i][1] - dc.u[end][j][1]) for (i, j) in pairs]
            Δρ = maximum(dρs)
            Δp = maximum(abs(prim(dg.u[end][i])[3] - prim(dc.u[end][j])[3]) for (i, j) in pairs)
            k = argmax(dρs)
            println(@sprintf("  info %s %s %s %s: %d matched, mean |Δρ| %.2e, 99th percentile %.2e, max at (%s)", name, m, join(Ns, "×"), T,
                             length(pairs), mean(dρs), quantile(dρs, 0.99), join((@sprintf("%.3f", v) for v in dc.x[end][pairs[k][2]]), ", ")))
        end
        @printf("| %s | %s | %s | %s | %s | %s | | %d / %d |\n", name, m, join(Ns, "×"), T, isnan(Δρ) ? "particles differ" : @sprintf("%.2e", Δρ),
                isnan(Δp) ? "–" : @sprintf("%.2e", Δp), length(dc.x[end]), length(dg.x[end]))
        tol = T == Float64 ? 1e-6 : 1e-2
        verdict("GPU", "$name $m $(join(Ns, "×")) $T: max |Δρ|, |Δp| vs CPU ≤ $tol", !isnan(Δρ) && max(Δρ, Δp) <= tol,
                isnan(Δρ) ? "particle sets differ" : @sprintf("%.2e", max(Δρ, Δp)))
    end
end


# -------------------------------------------------------------------------------------------------------------------
# Tests added 2026-11-13 (retest of HyperCloudCore #45 / HyperCloud #20)
# -------------------------------------------------------------------------------------------------------------------
# B11: the shape string with closures must give B5's runs
function lambda_test()
    println("| method | N | max |Δρ| lambda vs B5 | particles |")
    for m in string.(config_of("piston_channel_2d_lambda").defaults), Ns in ns_list("piston_channel_2d_lambda")
        a, pa = load_run("piston_channel_2d_lambda", m, Ns); b, pb = load_run("piston_channel_2d", m, Ns)
        if !(finished(a, pa) && finished(b, pb))
            println("| $m | $(join(Ns, "×")) | **missing/not finished** | |"); verdict("B11", "$m $(join(Ns, "×")): runs finished", false); continue
        end
        same = length(a.x[end]) == length(b.x[end])
        Δ = same ? maximum(abs(a.u[end][i][1] - b.u[end][i][1]) for i in eachindex(a.u[end])) : Inf
        @printf("| %s | %s | %.2e | %d / %d |\n", m, join(Ns, "×"), Δ, length(a.x[end]), length(b.x[end]))
        verdict("B11", "$m $(join(Ns, "×")): closures in the shape string give B5's run (|Δρ| ≤ 1e-12)", Δ <= 1e-12, @sprintf("%.2e", Δ))
    end
end

# B12: regular shock reflection in a channel
function channel_test()
    name = "channel_reflection_2d"; c = config_of(name)
    println("| method | N | region 2 ρ / p (exact) | region 3 ρ / p / flow angle (exact) |")
    for m in string.(c.defaults), Ns in ns_list(name)
        d, p = load_run(name, m, Ns)
        finished(d, p) || (println("| $m | $(join(Ns, "×")) | **not finished** | |"); verdict("B12", "$m $(join(Ns, "×")): finished", false); continue)
        θ = deg2rad(p[:wedge_angle]); xc = p[:wedge_x]; H = p[:channel_height]
        ρ₁, u₁, p₁ = prim(SVector(p[:IC_uL]...)); r = Main.bnd_channel_reflection(u₁[1] / sqrt(γ * p₁ / ρ₁), θ)
        β1, β2 = r.s1.β, r.s2.β; xi = xc + H / tan(β1)
        X, U = d.x[end], d.u[end]
        s2 = [i for i in eachindex(X) if 0.6 < X[i][1] < 0.95 && (X[i][1] - xc) * tan(θ) + 0.04 < X[i][2] < min((X[i][1] - xc) * tan(β1) - 0.04, H - 0.04)]
        s3 = [i for i in eachindex(X) if xi + 0.2 < X[i][1] < xi + 0.6 && H - (X[i][1] - xi) * tan(β2 - θ) + 0.04 < X[i][2] < H - 0.03]
        P2 = [prim(U[i]) for i in s2]; P3 = [prim(U[i]) for i in s3]
        ρ2, p2 = mean(first.(P2)), mean(last.(P2)); ρ3, p3 = mean(first.(P3)), mean(last.(P3)); a3 = mean(q -> atan(q[2][2], q[2][1]), P3)
        @printf("| %s | %s | %.4f / %.4f (%.4f / %.4f) | %.4f / %.4f / %+.2f° (%.4f / %.4f / 0°) [n = %d, %d] |\n", m, join(Ns, "×"),
                ρ2, p2, ρ₁ * r.ρ2r, p₁ * r.p2r, ρ3, p3, rad2deg(a3), ρ₁ * r.ρ3r, p₁ * r.p3r, length(s2), length(s3))
        if Ns == last(filter(n -> load_run(name, m, n)[1] !== nothing, ns_list(name)))   # judge the finest finished resolution
            verdict("B12", "$m $(join(Ns, "×")): region 2 and 3 states within 2 %, region 3 parallel to the wall (0.5°)",
                    max(abs(ρ2 / (ρ₁ * r.ρ2r) - 1), abs(p2 / (p₁ * r.p2r) - 1), abs(ρ3 / (ρ₁ * r.ρ3r) - 1), abs(p3 / (p₁ * r.p3r) - 1)) <= 0.02 &&
                    abs(a3) <= deg2rad(0.5),
                    @sprintf("ρ2 %+.2f %%, p2 %+.2f %%, ρ3 %+.2f %%, p3 %+.2f %%, angle %+.2f°", 100(ρ2 / (ρ₁ * r.ρ2r) - 1), 100(p2 / (p₁ * r.p2r) - 1),
                             100(ρ3 / (ρ₁ * r.ρ3r) - 1), 100(p3 / (p₁ * r.p3r) - 1), rad2deg(a3)))
        end
    end
end

# B13: potential vortex in an annulus
function annulus_test()
    name = get(ENV, "BND_ANNULUS", "annulus_vortex_2d"); c = config_of(name)
    println("| method | N | L1 ρ | max ρ | L1 u_θ | near walls (3h): max |Δρ| / max |Δu_θ| | bulk: max |Δρ| / max |Δu_θ| |")
    res = Dict{String, Vector{Any}}()
    for m in string.(c.defaults), Ns in ns_list(name)
        d, p = load_run(name, m, Ns)
        finished(d, p) || (println("| $m | $(join(Ns, "×")) | **not finished** | | | | |"); push!(get!(res, m, []), (Ns, nothing)); continue)
        f = exact_of(name, p); t = d.t[end]; h = 2.0 / Ns[1]
        X, U = d.x[end], d.u[end]
        er = Float64[]; eu = Float64[]; nearw = Bool[]
        for (q, u) in zip(X, U)
            ex = f(SVector(q[1], q[2], t)); r = hypot(q[1], q[2])
            ρ, v, _ = prim(u); ρe, ve, _ = prim(ex)
            push!(er, abs(ρ - ρe)); push!(eu, abs((-v[1] * q[2] + v[2] * q[1]) / r - (-ve[1] * q[2] + ve[2] * q[1]) / r))
            push!(nearw, r < 0.5 + 3h || r > 1 - 3h)
        end
        @printf("| %s | %s | %.3e | %.3e | %.3e | %.3e / %.3e | %.3e / %.3e |\n", m, join(Ns, "×"), mean(er), maximum(er), mean(eu),
                maximum(er[nearw]), maximum(eu[nearw]), maximum(er[.!nearw]), maximum(eu[.!nearw]))
        push!(get!(res, m, []), (Ns, (; l1 = mean(er), l1u = mean(eu), nw = maximum(eu[nearw]), bulk = maximum(eu[.!nearw]))))
    end
    for (m, rows) in sort(collect(res))
        ok = [r for r in rows if r[2] !== nothing]
        verdict("B13", "$m: all runs finished", length(ok) == length(rows))
        length(ok) >= 2 || continue
        os = [order(ok[i][2].l1, ok[i+1][2].l1, ok[i][1][1], ok[i+1][1][1]) for i in 1:length(ok) - 1]
        onw = [order(ok[i][2].nw, ok[i+1][2].nw, ok[i][1][1], ok[i+1][1][1]) for i in 1:length(ok) - 1]
        smooth = occursin("none", m)
        verdict("B13", "$m: L1(ρ) order ≥ $(smooth ? 1.5 : 1.0) at the finest pair", os[end] >= (smooth ? 1.5 : 1.0),
                "orders " * join((@sprintf("%.2f", o) for o in os), ", ") * "; near-wall max u_θ orders " * join((@sprintf("%.2f", o) for o in onw), ", "))
    end
end

# B14: BGK Stokes layer
function stokes_test()
    name = "bgk_stokes_2d"; c = config_of(name)
    println("| method | N | u at the wall row / U | profile error (RMS over y < 0.2) / U | mass change |")
    res = Dict{String, Vector{Any}}()
    for m in string.(c.defaults), Ns in ns_list(name)
        d, p = load_run(name, m, Ns)
        finished(d, p) || (println("| $m | $(join(Ns, "×")) | **not finished** | | |"); push!(get!(res, m, []), (Ns, nothing)); continue)
        f = exact_of(name, p); t = d.t[end]; Uw = p[:wall_speed]; h = 0.5 / Ns[2]
        X, U = d.x[end], d.u[end]
        sel = [i for i in eachindex(X) if X[i][2] < 0.2]
        e = [(U[i][2] / U[i][1] - f(SVector(X[i][1], X[i][2], t))[2]) / Uw for i in sel]
        wallrow = [U[i][2] / U[i][1] / Uw for i in eachindex(X) if X[i][2] < 0.75h]
        m0 = sum(u -> u[1], d.u[1]) / length(d.u[1]); m1 = sum(u -> u[1], U) / length(U)
        @printf("| %s | %s | %.3f | %.3e | %+.2e |\n", m, join(Ns, "×"), mean(wallrow), sqrt(mean(abs2, e)), m1 / m0 - 1)
        push!(get!(res, m, []), (Ns, (; err = sqrt(mean(abs2, e)))))
    end
    for (m, rows) in sort(collect(res))
        ok = [r for r in rows if r[2] !== nothing]
        verdict("B14", "$m: all runs finished", length(ok) == length(rows))
        isempty(ok) && continue
        es = [r[2].err for r in ok]
        verdict("B14", "$m: velocity profile within 5 % of U (RMS) at the finest N", es[end] <= 0.05, join((@sprintf("%.3e", v) for v in es), " → "))
    end
end

# B15: Mach 3 step, new slip walls vs the old custom walls (experiments/Mach3Step) at the same resolution and method
function mach3_test()
    println("| method | N | T | rel. L1 difference of ρ (bins of 1/80) new vs old | max ρ near the step corner new / old |")
    for (mnew, mold) in (("RK2MUSCL2(VK)", "RK2MUSCL2(VK)"), ("RK3MUSCL3(EPD1)", "RK3MUSCL3(EPD1)")), Ns in ((240, 80), (480, 160)), T in (Float64, Float32)
        pn = params_of("mach3step_shape_2d", mnew, Ns); pn[:T] = T
        po = params_of("Mach3Step", mold, Ns); po[:T] = T
        set_save_path!(joinpath(ROOT, SAVE))
        (does_sim_data_exist(pn, Val(:raw)) && does_sim_data_exist(po, Val(:raw))) || continue
        dn = load_sim_data(pn, :raw); do_ = load_sim_data(po, :raw)
        okn = dn.t[end] >= pn[:tmax] * (1 - 1e-6) && all(u -> all(isfinite, u), dn.u[end])
        oko = do_.t[end] >= po[:tmax] * (1 - 1e-6) && all(u -> all(isfinite, u), do_.u[end])
        if !(okn && oko)
            println("| $mnew | $(join(Ns, "×")) | $T | new finished $okn, old finished $oko | |"); verdict("B15", "$mnew $(join(Ns, "×")) $T: finished", okn); continue
        end
        function bins(d)
            s = zeros(240, 80); n = zeros(Int, 240, 80)
            for (q, u) in zip(d.x[end], d.u[end])
                i = clamp(1 + floor(Int, q[1] * 80), 1, 240); j = clamp(1 + floor(Int, q[2] * 80), 1, 80); s[i, j] += u[1]; n[i, j] += 1
            end
            return s ./ max.(n, 1), n
        end
        (bn, nn), (bo, no) = bins(dn), bins(do_)
        k = (nn .> 0) .& (no .> 0)
        rel = mean(abs.(bn[k] .- bo[k])) / mean(bo[k])
        corner(d) = maximum(u[1] for (q, u) in zip(d.x[end], d.u[end]) if abs(q[1] - 0.6) < 0.05 && abs(q[2] - 0.2) < 0.05)
        @printf("| %s | %s | %s | %.3e | %.3f / %.3f |\n", mnew, join(Ns, "×"), T, rel, corner(dn), corner(do_))
        verdict("B15", "$mnew $(join(Ns, "×")) $T: new walls within 5 % of the old (relative L1 of ρ)", rel <= 0.05, @sprintf("%.3e", rel))
    end
end

# B16: 3-D ball, static in a flow vs translating (Galilean), bins in r and the polar angle from the x axis
function sphere_bins(d, centre; rmin = 0.15, rmax = 0.5, nr = 5, nθ = 12, k = length(d.t))
    s = zeros(nr, nθ, 2); n = zeros(Int, nr, nθ)
    for (q, u) in zip(d.x[k], d.u[k])
        x = q[1] - centre[1]; r = sqrt(x^2 + q[2]^2 + q[3]^2)
        (r < rmin || r >= rmax) && continue
        ir = 1 + floor(Int, (r - rmin) / (rmax - rmin) * nr); iθ = clamp(1 + floor(Int, acos(clamp(x / r, -1, 1)) / π * nθ), 1, nθ)
        ρ, _, pp = prim(u); s[ir, iθ, 1] += ρ; s[ir, iθ, 2] += pp; n[ir, iθ] += 1
    end
    return s[:, :, 1] ./ max.(n, 1), s[:, :, 2] ./ max.(n, 1), n
end
function ball_test()
    println("| method | N | rel. difference static vs moving (ρ / p, ball frame, r ∈ [R, R+0.35]) |")
    for m in string.(config_of("ball_static_3d").defaults)
        dd = Float64[]
        for Ns in ns_list("ball_static_3d")
            ds, ps = load_run("ball_static_3d", m, Ns); dm, pm = load_run("ball_moving_3d", m, Ns)
            if !(finished(ds, ps) && finished(dm, pm))
                println("| $m | $(join(Ns, "×")) | **not finished** (static $(finished(ds, ps)), moving $(finished(dm, pm))) |")
                verdict("B16", "$m $(join(Ns, "×")): runs finished", false); continue
            end
            t = dm.t[end]
            ρa, pa, na = sphere_bins(ds, (0.0, 0.0, 0.0)); ρb, pb, nb = sphere_bins(dm, (0.075 - 0.5t, 0.0, 0.0))
            ok = (na .> 0) .& (nb .> 0)
            dρ = mean(abs.(ρa[ok] .- ρb[ok])) / (maximum(ρa[ok]) - minimum(ρa[ok]))
            dp = mean(abs.(pa[ok] .- pb[ok])) / (maximum(pa[ok]) - minimum(pa[ok]))
            @printf("| %s | %s | %.3e / %.3e |\n", m, join(Ns, "×"), dρ, dp)
            push!(dd, max(dρ, dp))
        end
        length(dd) >= 2 && verdict("B16", "$m: Galilean difference decreases with N", all(diff(dd) .< 0), join((@sprintf("%.3e", v) for v in dd), " → "))
        isempty(dd) || verdict("B16", "$m: Galilean difference < 10 % of the perturbation at the finest N (coarse 3-D)", dd[end] < 0.1, @sprintf("%.3e", dd[end]))
    end
end

# -------------------------------------------------------------------------------------------------------------------
# load every config at top level first: their files define the exact solutions, which code compiled before the include
# could not call (world age)
for name in ("wall_reflection_1d", "piston_1d", "receding_piston_1d", "acoustic_wall_1d", "oscillating_piston_1d",
             "piston_channel_2d", "wedge_2d", "disc_static_2d", "disc_moving_2d", "disc_rotating_2d", "wall_reflection_3d",
             "bgk_wall_reflection_1d", "freestream_2d", "freestream_3d", "piston_channel_2d_lambda", "channel_reflection_2d",
             "annulus_vortex_2d", "bgk_stokes_2d", "mach3step_shape_2d", "Mach3Step", get(ENV, "BND_ANNULUS", "annulus_vortex_2d"),
             "ball_static_3d", "ball_moving_3d")
    config_of(name)
end
for t in TESTS
    t == "B1"  && (header("B1", "1-D shock reflection at a static slip wall"); shock_test("B1", "wall_reflection_1d", :wall))
    t == "B2"  && (header("B2", "1-D piston driven into a gas at rest"); shock_test("B2", "piston_1d", :piston))
    t == "B3"  && (header("B3", "1-D receding piston (rarefaction)"); rarefaction_test())
    t == "B4a" && (header("B4a", "1-D acoustic pulse reflected by a static slip wall"); acoustic_test("B4a", "acoustic_wall_1d", :eps, 1.5))
    t == "B4b" && (header("B4b", "1-D oscillating piston (linear acoustics)"); acoustic_test("B4b", "oscillating_piston_1d", :osc, nothing; behind_front = true))
    t == "B5"  && (header("B5", "2-D piston in a channel with slip walls"); shock_test("B5", "piston_channel_2d", :piston; tol_plateau = 0.02))
    t == "B6"  && (header("B6", "2-D Mach 2 flow over a 15° wedge"); wedge_test())
    t == "B7"  && (header("B7", "2-D disc: static vs translating, rotating"); disc_test())
    t == "B8"  && (header("B8", "3-D shock reflection in a box with slip walls"); shock_test("B8", "wall_reflection_3d", :wall; tol_plateau = 0.02))
    t == "B9"  && (header("B9", "1-D BGK specular reflection vs Euler"); shock_test("B9", "bgk_wall_reflection_1d", :wall; tol_plateau = 0.015))
    t == "B11" && (header("B11", "closures in shape strings"); lambda_test())
    t == "B12" && (header("B12", "2-D regular shock reflection in a channel"); channel_test())
    t == "B13" && (header("B13", "potential vortex between curved static walls"); annulus_test())
    t == "B14" && (header("B14", "BGK Stokes layer at a sliding diffuse wall"); stokes_test())
    t == "B15" && (header("B15", "Mach 3 step: new slip walls vs the old custom walls"); mach3_test())
    t == "B16" && (header("B16", "3-D ball: static vs translating"); ball_test())
    t == "B10" && (header("B10", "free-stream preservation along slip walls"); freestream_test("freestream_2d"); freestream_test("freestream_3d"))
end
haskey(ENV, "BND_COMPARE") && compare_runs(ENV["BND_COMPARE"])
println("\n=== Summary: $(count(last, VERDICTS)) PASS, $(count(!last, VERDICTS)) FAIL")
for (k, ok) in VERDICTS
    ok || println("  FAIL  ", k)
end
