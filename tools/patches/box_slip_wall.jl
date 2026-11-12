# Diagnostic patch (not part of HyperCloud): `BoxSlip()`, the slip wall of HyperCloud with the wall normal snapped to the
# nearest coordinate axis. Behind the edges and corners of a box the ghosts get the corner normal (pointing to the edge,
# diagonal), with which `SlipWall` rotates a velocity parallel to the wall into the wall (u = (1, 0) behind the corner of
# a floor becomes (0, −1)). With the axis normal the ghost is reflected in the plane of its own face. Only meaningful
# for axis-aligned walls (boxes); used by the boundary tests (experiments/Boundary) to confirm that diagnosis:
#   SIM_PATCHES=tools/patches/box_slip_wall.jl SIM_SET="Grid_bc=Dict{Int,AbstractBoundaryCondition}(..., 3 => MirrorBC(BoxSlip()), ...)"
struct BoxSlip end
@inline function (::BoxSlip)(eq::HyperCloud.EulerEquation{D, M, T}, U::HyperCloud.State{M, T}, w::HyperCloud.HyperCloudCore.WallPoint{D, T}) where {D, M, T}
    k = argmax(abs.(w.normal))
    n = HyperCloud.Space{D, T}(ntuple(d -> d == k ? sign(w.normal[d]) : zero(T), Val(D)))
    return HyperCloud.SlipWall()(eq, U, HyperCloud.HyperCloudCore.WallPoint(w.position, n, w.distance, w.velocity))
end
HyperCloud.HyperCloudCore.requires_shape(::HyperCloud.HyperCloudCore.MirrorBC{<:Any, BoxSlip}) = true
