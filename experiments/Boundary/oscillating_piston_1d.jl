# B4b: a piston face at x = 1 oscillating as −a (1 − cos ωt) (ω = 8π, a ω / c₀ = 1e-4) on a gas at rest: it radiates a
# left-going sound wave u(x, t) = v_p(t − (1 − x)/c₀) (exact_oscillating_piston, linear acoustics). The face moves far less
# than a spacing, so this tests the wall velocity in the slip operator (u' = 2w − u) on moving ghosts. t = 0.5.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    ω = 8π; a = 1e-4 * sqrt(BND_GAMMA) / ω
    shape = "intersect(Tagged(Cuboid((T(0),), (T(1.5),)), 1), Moving(Tagged(HalfSpace((T(1),), (T(1),)), 2), oscillating_from_rest($a, $ω, T)))"
    shared = bnd_shared(1, :tmax => 0.5, :Grid_domain => :shape, :Grid_shape => shape, :Grid_mins => (0.0,),
                        :Grid_maxs => (1.5,), :Grid_Ns => (300,), :Grid_bc => BND_BCD(1 => slip_wall(), 2 => slip_wall()),
                        bnd_uniform(1, bnd_cons(1.0, (0.0,), 1.0))..., :piston_face => 1.0, :osc_a => a, :osc_omega => ω)
    varied = Dict{Symbol, Vector}(:Grid_Ns__1 => [150, 300, 600, 1200, 2400])
    return bnd_config(shared, [BND_SMOOTH_METHODS; "RK3MUSCL3(EPD1,AR,MLS2)"]; varied = varied,
                      reference = :exact_oscillating_piston, sources = [@__FILE__])
end
