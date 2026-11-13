# Diagnostic patch (not part of HyperCloud): `CircleSlip()`, the slip wall of HyperCloud with the pressure gradient that
# a flow along a curved wall needs, ∂p/∂n = ρ u_t² (n·r̂) / R, for walls that are circles about the origin (R = |x_w|,
# r̂ = x_w / R; the wall acceleration of the WallPoint is not used: static walls). The ghost's pressure is
# p' = p + 2 d ρ u_t² (n·r̂) / R. Used by experiments/Boundary/annulus_vortex_2d_curv.jl to test whether the missing
# curvature term is what limits the potential vortex between curved walls (B13) to first order (retest 2026-11-13).
struct CircleSlip end
@inline function (::CircleSlip)(eq::HyperCloud.EulerEquation{D, M, T}, U::HyperCloud.State{M, T}, w::HyperCloud.HyperCloudCore.WallPoint{D, T}) where {D, M, T}
    V  = HyperCloud.cons2prim(eq, U)
    u  = HyperCloud.Space{D, T}(ntuple(d -> V[1 + d], Val(D)))
    n  = w.normal
    un = sum(u .* n)
    ut2 = sum(abs2, u - un * n)
    R  = sqrt(sum(abs2, w.position)); rhat = w.position / R
    p2 = V[M] + 2 * w.distance * V[1] * ut2 * sum(n .* rhat) / R
    return HyperCloud.prim2cons(eq, HyperCloud.State{M, T}(V[1], (u - (2 * un) * n)..., p2))
end
HyperCloud.HyperCloudCore.requires_shape(::HyperCloud.HyperCloudCore.MirrorBC{<:Any, CircleSlip}) = true
