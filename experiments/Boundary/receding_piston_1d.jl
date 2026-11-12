# B3: a piston face starting at x = 0.6 receding at 0.5 from a gas at rest (ρ = p = 1) on its left: a centred rarefaction
# (exact_receding_piston). The sweep inserts particles behind the face. Closed tube: the mass stays constant physically; the
# sweep's insertions interpolate (not conservative by design), so the mass drift is reported, not required to vanish.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    shape = "intersect(Tagged(Cuboid((T(0),), (T(1),)), 1), Moving(Tagged(HalfSpace((T(0.6),), (T(1),)), 2), translating((T(0.5),))))"
    shared = bnd_shared(1, :tmax => 0.3, :Grid_domain => :shape, :Grid_shape => shape, :Grid_mins => (0.0,),
                        :Grid_maxs => (1.0,), :Grid_Ns => (200,), :Grid_bc => BND_BCD(1 => slip_wall(), 2 => slip_wall()),
                        bnd_uniform(1, bnd_cons(1.0, (0.0,), 1.0))..., :piston_speed => 0.5, :piston_face => 0.6)
    varied = Dict{Symbol, Vector}(:Grid_Ns__1 => [100, 200, 400, 800, 1600])
    return bnd_config(shared, BND_METHODS; varied = varied, reference = :exact_receding_piston, sources = [@__FILE__])
end
