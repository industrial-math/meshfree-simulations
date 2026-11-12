# Diagnostic patch (not part of HyperCloud): `SlipNoAcc()`, HyperCloud's slip wall with the wall acceleration of the
# `WallPoint` dropped (the four-argument constructor leaves it zero), i.e. the slip wall of HyperCloud 5831ada with an even
# pressure mirror. Used by experiments/Boundary/disc_rotating_2d_noacc.jl to test whether the pressure term of
# HyperCloud #20 (p' = p − 2dρ n·a with the material acceleration of the wall points) is what drives a gas at rest
# around a rotating disc (retest 2026-11-13).
struct SlipNoAcc end
@inline (::SlipNoAcc)(eq::HyperCloud.EulerEquation{D, M, T}, U::HyperCloud.State{M, T}, w::HyperCloud.HyperCloudCore.WallPoint{D, T}) where {D, M, T} =
    HyperCloud.SlipWall()(eq, U, HyperCloud.HyperCloudCore.WallPoint(w.position, w.normal, w.distance, w.velocity))
HyperCloud.HyperCloudCore.requires_shape(::HyperCloud.HyperCloudCore.MirrorBC{<:Any, SlipNoAcc}) = true
