# B12: Mach 2.5 flow (ρ = 1.4, u = 2.5, p = 1) in the channel [0, 2] × [0, 0.6] over a 10° ramp from x = 0.2: the incident
# oblique shock (β₁ = 31.85°) reflects regularly at the top slip wall (x_i ≈ 1.165, reflected β₂ = 37.68° relative to the
# region-2 flow), region 3 behind it has ρ/ρ₁ = 2.281, p/p₁ = 3.225, flow parallel to the wall (exact_channel_reflection).
# Slip walls: floor (3), top (4), ramp (5, a half space); inflow FixedDirichlet (1), outflow ExtrapolationBC(1) (2). The
# corners of the top wall with inflow and outflow, and of the ramp with the outflow, test the corner ghosts. t = 2.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    θ = deg2rad(10.0)
    shape = "intersect(Cuboid((T(0), T(0)), (T(2), T(0.6))), Tagged(HalfSpace((T(0.2), T(0)), (T($(sin(θ))), T($(-cos(θ))))), 5))"
    out = ExtrapolationBC(1)
    shared = bnd_shared(2, :tmax => 2.0, :Grid_domain => :shape, :Grid_shape => shape, :Grid_mins => (0.0, 0.0),
                        :Grid_maxs => (2.0, 0.6), :Grid_Ns => (200, 60),
                        :Grid_bc => BND_BCD(1 => FixedDirichlet(), 2 => out, 3 => slip_wall(), 4 => slip_wall(), 5 => slip_wall()),
                        bnd_uniform(2, bnd_cons(1.4, (2.5, 0.0), 1.0))..., :wedge_angle => 10.0, :wedge_x => 0.2,
                        :channel_height => 0.6)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(200, 60), (400, 120), (800, 240)])
    return bnd_config(shared, BND_METHODS_MD; varied = varied, reference = :exact_channel_reflection, sources = [@__FILE__])
end
