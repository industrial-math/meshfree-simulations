# B16b: the same ball translating at (-0.5, 0, 0) through a gas at rest, from x = 0.075 to -0.075 at t = 0.3: in the ball frame the flow of B16a;
# [-0.75, 0.75]³ with FixedDirichlet far field (faces 1-6; the waves stay inside until t = 0.3), jittered, t = 0.3.
# The 3-D counterpart of B7 (disc_*_2d): moving piece, sweep and curved slip wall in 3-D.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    d = FixedDirichlet()
    shared = bnd_shared(3, :tmax => 0.3, :Grid_domain => :shape, :Grid_shape => "Cuboid((T(-0.75), T(-0.75), T(-0.75)), (T(0.75), T(0.75), T(0.75))) - Moving(Tagged(Ball((T(0.075), T(0), T(0)), T(0.15)), 7), translating((-T(0.5), T(0), T(0))))",
                        :Grid_mins => (-0.75, -0.75, -0.75), :Grid_maxs => (0.75, 0.75, 0.75), :Grid_Ns => (40, 40, 40),
                        :Grid_bc => BND_BCD(1 => d, 2 => d, 3 => d, 4 => d, 5 => d, 6 => d, 7 => slip_wall()),
                        bnd_uniform(3, bnd_cons(1.0, (0.0, 0.0, 0.0), 1.0))..., :disc_radius => 0.15)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(40, 40, 40), (60, 60, 60)])
    return bnd_config(shared, ["RK2MUSCL2(VK,AR,MLS2)"]; varied = varied, sources = [@__FILE__])
end
