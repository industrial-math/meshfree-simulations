# Dissection of the CUDA Float64 ExtrapolationBC drift (finding 2 of reports/2026-11-13-boundary-retest.md): one call of
# the condition on uniform data, CPU vs device, Float32 and Float64, and a debug kernel that records the donor, the fit
# degree and the support of every ghost on the device.
#     julia --project=<env with CUDACore> tools/probe_extrap_dev.jl
using Printf, StaticArrays, LinearAlgebra
using HyperCloud
const LOCAL = get(ENV, "PROBE_LOCAL", "0") == "1"   # KernelAbstractions CPU instead of CUDA (to test the probe)
LOCAL || @eval using CUDACore
const HCC = HyperCloudCore
const BCD = Dict{Int, AbstractBoundaryCondition}

# The donor search and degree rule of `_ghost_fit_body!`, written to arrays instead of evaluating the fit
@inline function dbg_body!(i, out_j, out_q, out_n, out_u, buf, pos, isb, tags, normals, wdist, orders, ranges, indices, wf, wrap, tag, ::Val{Q}, ::Val{D}) where {Q, D}
    @inbounds begin
        out_j[i] = -1
        (isb[i] && tags[i] == tag) || return nothing
        L, Li, invL = wrap
        x_t = pos[i]
        j, best = HCC._nearest_interior(i, x_t, ranges, indices, isb, pos, L, Li)
        if j == 0
            for k in ranges[i]
                j2, best2 = HCC._nearest_interior(indices[k], x_t, ranges, indices, isb, pos, L, Li)
                (j2 != 0 && best2 < best) && (j = j2; best = best2)
            end
        end
        out_j[i] = j
        j == 0 && return nothing
        q = Q
        n_sup = HCC._support_count(j, ranges, indices, isb)
        out_n[i] = n_sup
        out_q[i] = q
        U = HCC._fit_eval(Val(Q), q, j, x_t, buf, ranges[j], indices, pos, isb, L, Li, wf, invL)
        out_u[i] = U[1]
    end
    return nothing
end

function run_case(T, Q, backend)
    geom = get_rectangular_domain(T, (zero(T),), (one(T),); bc_map = BCD(1 => ExtrapolationBC(Q), 2 => ExtrapolationBC(Q)))
    h = T(1 / 200)
    pg = ParticleGrid(geom, (h,), ExponentialWeightFunction(T(1), T(2.5) * h), 3; randomness = (T(0.3) * h,))
    for i in 1:pg.meta.N; pg.rhos[i] = State{3, T}(1, 0, T(2.5)); end
    eq = EulerEquation(Val(1), T)
    N = pg.meta.N
    if backend == :cpu
        set_backend!(PolyesterBackend()); g = pg
    else
        LOCAL ? set_backend!(KABackend(HCC.KA.CPU())) : set_backend!(KABackend(CUDABackend())); g = HCC.device_grid(LOCAL ? Array : CuArray, pg)
    end
    buf = copy(g.rhos)
    for tag in (1, 2); ExtrapolationBC(Q)(g, buf, tag, nothing, eq, zero(T)); end
    hb = Array(buf)[1:N]
    isb = Array(g.core.is_boundary)[1:N]
    dev = maximum(i -> maximum(abs.(hb[i] .- State{3, T}(1, 0, T(2.5)))), findall(isb))
    # debug kernel
    oj = (backend == :cpu || LOCAL) ? zeros(Int, N) : CUDACore.zeros(Int, N)
    oq, on = similar(oj), similar(oj)
    ou = (backend == :cpu || LOCAL) ? zeros(T, N) : CUDACore.zeros(T, N)
    nb = g.neighbor
    wrap = (g.domain.L_wrap, g.domain.invL_wrap, one(T) / minimum(g.meta.dx))
    for tag in (1, 2)
        HCC.foreach_particle(dbg_body!, get_backend(), N, (oj, oq, on, ou, g.rhos, g.core.positions, g.core.is_boundary, g.core.tags,
            g.core.normals, g.core.wall_distances, g.core.particle_orders, nb.ranges, nb.indices, nb.weight_func, wrap, tag, Val(Q), Val(1)))
    end
    set_backend!(PolyesterBackend())
    return (dev = dev, ghosts = findall(isb), u = hb, j = Array(oj), q = Array(oq), n = Array(on), ufit = Array(ou))
end

for T in (Float64, Float32), Q in (0, 1)
    c = run_case(T, Q, :cpu); d = run_case(T, Q, :cuda)
    @printf("%s ExtrapolationBC(%d): max |ghost - 1| CPU %.3e, CUDA %.3e; donors differ at %d ghosts; supports differ at %d; debug fit max |u - 1| CPU %.3e CUDA %.3e\n",
            T, Q, c.dev, d.dev, count(g -> c.j[g] != d.j[g], c.ghosts), count(g -> c.n[g] != d.n[g], c.ghosts),
            maximum(abs.(c.ufit[c.ghosts] .- 1)), maximum(abs.(d.ufit[d.ghosts] .- 1)))
    bad = [g for g in d.ghosts if abs(d.u[g][1] - 1) > 100eps(T)]
    for g in bad[1:min(end, 4)]
        @printf("   ghost %d: CUDA ρ %.12f (CPU %.12f), donor %d/%d, support %d/%d, debug fit %.12f\n", g, d.u[g][1], c.u[g][1], d.j[g], c.j[g], d.n[g], c.n[g], d.ufit[g])
    end
end
