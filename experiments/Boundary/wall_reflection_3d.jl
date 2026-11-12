# B8: B1 in 3-D: a gas (1, (1, 0, 0), 1) in the box [0, 0.6] × [0, 0.12]² against a slip wall at x = 0.6 (tag 2), slip
# walls on the four side faces (3-6), inflow held at x = 0 (1). Planar exact solution (exact_wall_reflection); exercises
# the 3-D ghost fits (degree ≤ 3), edges and corners. t = 0.25.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    wall = slip_wall()
    shared = bnd_shared(3, :tmax => 0.25, :Grid_domain => :rectangular, :Grid_mins => (0.0, 0.0, 0.0),
                        :Grid_maxs => (0.6, 0.12, 0.12), :Grid_Ns => (60, 12, 12),
                        :Grid_bc => BND_BCD(1 => FixedDirichlet(), 2 => wall, 3 => wall, 4 => wall, 5 => wall, 6 => wall),
                        bnd_uniform(3, bnd_cons(1.0, (1.0, 0.0, 0.0), 1.0))..., :wall_x => 0.6)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(60, 12, 12), (120, 24, 24), (240, 48, 48)])
    return bnd_config(shared, BND_METHODS_MD; varied = varied, reference = :exact_wall_reflection, sources = [@__FILE__])
end
