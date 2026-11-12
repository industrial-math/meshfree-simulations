# B10b: B10a in 3-D: uniform flow (1, (1, 0, 0), 1) through [0, 0.6] × [0, 0.12]² with slip walls on the four side faces
# (3-6), inflow held at x = 0 (1), ExtrapolationBC(1) outflow at x = 0.6 (2). Exact: the uniform state. t = 0.25.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    wall = slip_wall()
    shared = bnd_shared(3, :tmax => 0.25, :Grid_domain => :rectangular, :Grid_mins => (0.0, 0.0, 0.0),
                        :Grid_maxs => (0.6, 0.12, 0.12), :Grid_Ns => (60, 12, 12),
                        :Grid_bc => BND_BCD(1 => FixedDirichlet(), 2 => ExtrapolationBC(1), 3 => wall, 4 => wall, 5 => wall,
                                            6 => wall),
                        bnd_uniform(3, bnd_cons(1.0, (1.0, 0.0, 0.0), 1.0))...)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(60, 12, 12), (120, 24, 24)])
    return bnd_config(shared, BND_METHODS_MD; varied = varied, sources = [@__FILE__])
end
