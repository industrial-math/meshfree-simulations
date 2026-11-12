# B5: the piston of B2 in a 2-D channel [0, 1.5] × [0, 0.25] with slip walls (bottom 3, top 4, left 1) and the piston face
# (tag 5, a Moving half space from x = 1, speed 0.5) on a jittered cloud: the exact solution is the planar one
# (exact_piston_planar). Exercises the moving face in 2-D, its corners with the static walls, and the sweep along walls.
# N = (Nx, Ny) with dx = 1.5/Nx = 0.25/Ny.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    shape = "intersect(Cuboid((T(0), T(0)), (T(1.5), T(0.25))), " *
            "Moving(Tagged(HalfSpace((T(1), T(0)), (T(1), T(0))), 5), translating((-T(0.5), T(0)))))"
    wall = slip_wall()
    shared = bnd_shared(2, :tmax => 0.3, :Grid_domain => :shape, :Grid_shape => shape, :Grid_mins => (0.0, 0.0),
                        :Grid_maxs => (1.5, 0.25), :Grid_Ns => (150, 25),
                        :Grid_bc => BND_BCD(1 => wall, 2 => wall, 3 => wall, 4 => wall, 5 => wall),
                        bnd_uniform(2, bnd_cons(1.0, (0.0, 0.0), 1.0))..., :piston_speed => 0.5, :piston_face => 1.0)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(150, 25), (300, 50), (600, 100)])
    return bnd_config(shared, BND_METHODS_MD; varied = varied, reference = :exact_piston_planar, sources = [@__FILE__])
end
