# B7b: the same disc translating at (-0.5, 0) through a gas at rest, from x = 0.075 to -0.075 at t = 0.3: in the disc's frame the flow of B7a (Galilean invariance);
# [-1, 1]² with FixedDirichlet far field (the waves stay inside until t = 0.3), jittered cloud, t = 0.3.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    d = FixedDirichlet()
    shared = bnd_shared(2, :tmax => 0.3, :Grid_domain => :shape, :Grid_shape => "Cuboid((T(-1), T(-1)), (T(1), T(1))) - Moving(Tagged(Ball((T(0.075), T(0)), T(0.15)), 5), translating((-T(0.5), T(0))))",
                        :Grid_mins => (-1.0, -1.0), :Grid_maxs => (1.0, 1.0), :Grid_Ns => (100, 100),
                        :Grid_bc => BND_BCD(1 => d, 2 => d, 3 => d, 4 => d, 5 => slip_wall()),
                        bnd_uniform(2, bnd_cons(1.0, (0.0, 0.0), 1.0))..., :disc_radius => 0.15)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(100, 100), (200, 200), (400, 400)])
    return bnd_config(shared, BND_METHODS_MD; varied = varied, sources = [@__FILE__])
end
