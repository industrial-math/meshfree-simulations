# B11: B5 (piston_channel_2d) with the shape string written with anonymous functions: an identity tag map on the channel
# and the piston motion as a closure (the translation of translating((-0.5, 0)) spelled out). Closures in shape strings
# failed with a world-age MethodError before HyperCloudCore #45; the runs must equal B5's.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    shape = "intersect(Tagged(Cuboid((T(0), T(0)), (T(1.5), T(0.25))), t -> t), " *
            "Moving(Tagged(HalfSpace((T(1), T(0)), (T(1), T(0))), 5), " *
            "t -> RigidMotion(Space{2, T}(-T(0.5) * T(t), zero(T)), SMatrix{2, 2, T, 4}(1, 0, 0, 1), Space{2, T}(-T(0.5), zero(T)), zero(SMatrix{2, 2, T, 4}))))"
    wall = slip_wall()
    shared = bnd_shared(2, :tmax => 0.3, :Grid_domain => :shape, :Grid_shape => shape, :Grid_mins => (0.0, 0.0),
                        :Grid_maxs => (1.5, 0.25), :Grid_Ns => (150, 25),
                        :Grid_bc => BND_BCD(1 => wall, 2 => wall, 3 => wall, 4 => wall, 5 => wall),
                        bnd_uniform(2, bnd_cons(1.0, (0.0, 0.0), 1.0))..., :piston_speed => 0.5, :piston_face => 1.0)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(150, 25), (300, 50)])
    return bnd_config(shared, BND_METHODS_MD; varied = varied, reference = :exact_piston_planar, sources = [@__FILE__])
end
