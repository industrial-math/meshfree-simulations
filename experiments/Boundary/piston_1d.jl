# B2: a piston face starting at x = 1 driven at 0.5 into a gas at rest (ρ = p = 1) in the closed tube [0, x_f(t)]
# (HyperCloud's euler_1d_piston, here on a jittered cloud and with the review methods). Moving slip wall: the ghosts follow
# the face, the sweep removes the covered particles. Checks: plateau, shock position, L1 order, mass (closed tube: constant).
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    shape = "intersect(Tagged(Cuboid((T(0),), (T(1.5),)), 1), Moving(Tagged(HalfSpace((T(1),), (T(1),)), 2), translating((-T(0.5),))))"
    shared = bnd_shared(1, :tmax => 0.3, :Grid_domain => :shape, :Grid_shape => shape, :Grid_mins => (0.0,),
                        :Grid_maxs => (1.5,), :Grid_Ns => (300,), :Grid_bc => BND_BCD(1 => slip_wall(), 2 => slip_wall()),
                        bnd_uniform(1, bnd_cons(1.0, (0.0,), 1.0))..., :piston_speed => 0.5, :piston_face => 1.0)
    varied = Dict{Symbol, Vector}(:Grid_Ns__1 => [150, 300, 600, 1200, 2400])     # dx = 1.5/N (as B1's 100 … 1600 per unit)
    return bnd_config(shared, BND_METHODS; varied = varied, reference = :exact_piston_planar, sources = [@__FILE__])
end
