# Diagnostic variant of B13 (annulus_vortex_2d) with tools/patches/annulus_curv_slip.jl: slip walls whose ghost pressure
# carries the curvature term ∂p/∂n = ρ u_t² / R of a flow along a curved wall (retest 2026-11-13).
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))
isdefined(@__MODULE__, :CircleSlip) || Base.include(@__MODULE__, joinpath(@__DIR__, "..", "..", "tools", "patches", "annulus_curv_slip.jl"))

function get_config()
    shape = "Ball((T(0), T(0)), T(1)) - Tagged(Ball((T(0), T(0)), T(0.5)), 2)"
    shared = bnd_shared(2, :tmax => 2.0, :Grid_domain => :shape, :Grid_shape => shape, :Grid_mins => (-1.0, -1.0),
                        :Grid_maxs => (1.0, 1.0), :Grid_Ns => (50, 50),
                        :Grid_bc => BND_BCD(1 => MirrorBC(CircleSlip()), 2 => MirrorBC(CircleSlip())),
                        :IC_name => :bnd_vortex, :IC_gamma => 0.25, :IC_rout => 1.0, :vortex_gamma => 0.25, :vortex_rout => 1.0)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(50, 50), (100, 100), (200, 200), (400, 400)])
    return bnd_config(shared, BND_SMOOTH_METHODS; varied = varied, reference = :exact_annulus_vortex, sources = [@__FILE__])
end
