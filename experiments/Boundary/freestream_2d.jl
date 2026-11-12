# B10a: free-stream preservation: a uniform flow (ρ, u, v, p) = (1, 1, 0, 1) through the channel [0, 1] × [0, 0.25] with
# slip walls along it (3, 4), inflow held at x = 0 (1, FixedDirichlet) and ExtrapolationBC(1) outflow (2). The exact
# solution is the uniform state; any deviation comes from the boundary treatment (walls, and the corners where the walls
# meet the inflow and outflow). t = 0.5.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    shared = bnd_shared(2, :tmax => 0.5, :Grid_domain => :rectangular, :Grid_mins => (0.0, 0.0), :Grid_maxs => (1.0, 0.25),
                        :Grid_Ns => (100, 25),
                        :Grid_bc => BND_BCD(1 => FixedDirichlet(), 2 => ExtrapolationBC(1), 3 => slip_wall(), 4 => slip_wall()),
                        bnd_uniform(2, bnd_cons(1.0, (1.0, 0.0), 1.0))...)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(100, 25), (200, 50), (400, 100)])
    return bnd_config(shared, BND_METHODS_MD; varied = varied, sources = [@__FILE__])
end
