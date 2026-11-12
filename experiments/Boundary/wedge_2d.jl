# B6: Mach 2 flow (ρ = 1.4, u = 2, p = 1, c = 1) over a 15° ramp starting at x = 0.2 on the floor of [0, 1] × [0, 0.6]:
# attached oblique shock at β = 45.34° from the corner with the Rankine–Hugoniot state parallel to the ramp behind it
# (exact_wedge). Inflow FixedDirichlet (1), outflow ExtrapolationBC(1) right (2) and top (4), slip walls on the floor (3)
# and the ramp (5, a half space: the corner and the ramp's normal come from the shape). t = 1.2 (≈ 2.4 transits).
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    θ = deg2rad(15.0)
    shape = "intersect(Cuboid((T(0), T(0)), (T(1), T(0.6))), " *
            "Tagged(HalfSpace((T(0.2), T(0)), (T($(sin(θ))), T($(-cos(θ))))), 5))"
    out = ExtrapolationBC(1)
    shared = bnd_shared(2, :tmax => 1.2, :Grid_domain => :shape, :Grid_shape => shape, :Grid_mins => (0.0, 0.0),
                        :Grid_maxs => (1.0, 0.6), :Grid_Ns => (100, 60),
                        :Grid_bc => BND_BCD(1 => FixedDirichlet(), 2 => out, 3 => slip_wall(), 4 => out, 5 => slip_wall()),
                        bnd_uniform(2, bnd_cons(1.4, (2.0, 0.0), 1.0))..., :wedge_angle => 15.0, :wedge_x => 0.2)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(100, 60), (200, 120), (400, 240)])
    return bnd_config(shared, BND_METHODS_MD; varied = varied, reference = :exact_wedge, sources = [@__FILE__])
end
