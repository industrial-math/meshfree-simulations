# B4a: a smooth right-going acoustic pulse (ε = 1e-6, σ = 0.04, centred at 0.5) reflected by a static slip wall at x = 1:
# linear acoustics gives the incident pulse plus its mirror image (exact_acoustic_wall). t = 0.6: the reflected pulse is
# back at x ≈ 0.79, clear of the wall. Unlimited MUSCL2/3 (and MUSCL3 with MOOD EPD1): the order of accuracy with a wall.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    shared = bnd_shared(1, :tmax => 0.6, :Grid_domain => :rectangular, :Grid_mins => (0.0,), :Grid_maxs => (1.0,),
                        :Grid_Ns => (200,), :Grid_bc => BND_BCD(1 => ExtrapolationBC(1), 2 => slip_wall()),
                        :IC_name => :bnd_acoustic, :IC_eps => 1e-6, :IC_x0 => 0.5, :IC_sigma => 0.04, :wall_x => 1.0)
    varied = Dict{Symbol, Vector}(:Grid_Ns__1 => [100, 200, 400, 800, 1600])
    return bnd_config(shared, [BND_SMOOTH_METHODS; "RK3MUSCL3(EPD1,AR,MLS2)"]; varied = varied,
                      reference = :exact_acoustic_wall, sources = [@__FILE__])
end
