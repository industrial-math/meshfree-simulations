# B9: B1 for the BGK model near the Euler limit (τ = 1e-4, 24 uniform velocities up to 6, Chu reduction): the slip wall is
# a specular reflection (an exact node flip for this axis-aligned wall at rest), compared with the Euler Rankine–Hugoniot
# state (exact_wall_reflection). Methods of experiments/BGK/bgk_sod.jl (IMEX ARS222). Variant "diffuse": an isothermal
# diffuse wall at the gas temperature behind the reflected shock instead (reported, no Euler limit at the wall).
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))
module _bgk_wall_Base
    using HyperCloud, StaticArrays
    Base.include(@__MODULE__, joinpath(@__DIR__, "..", "BGK", "bgk_sod.jl"))
end

function get_config()
    shared = Dict{Symbol, Any}(
        :PDE_name => :bgk, :PDE_D => 1, :PDE_gamma => BND_GAMMA, :PDE_Nv => 24, :PDE_vmax => 6.0,
        :PDE_velocity_grid => :uniform, :PDE_tau => 1e-4, :T => Float64,
        :sim_func_name => :run_bgk_simulation, :tmax => 0.4, :snapshots => 10,
        :Grid_domain => :rectangular, :Grid_mins => (0.0,), :Grid_maxs => (1.0,), :Grid_Ns => (200,),
        :Grid_periodic => false, :Grid_bc => BND_BCD(1 => FixedDirichlet(), 2 => slip_wall()),
        :Grid_randomness_factor => (0.2,), :Grid_seed => 7, :Grid_mover => :none,
        :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
        bnd_uniform(1, bnd_cons(1.0, (1.0,), 1.0))..., :wall_x => 1.0, :Time_CFL => 0.2)
    base = _bgk_wall_Base.get_config().methods
    methods = Dict{Symbol, Dict{Symbol, Any}}()
    for m in ("ARS222MUSCL2(VK)", "ARS222MUSCL2(EPD2)")
        methods[Symbol(m)] = base[Symbol(m)]
    end
    # gas behind the reflected shock: θ = p₂/ρ₂ of the Rankine–Hugoniot state
    ρ₂, p₂, _ = HyperCloud.piston_state(1.0, 1.0, 1.0, BND_GAMMA)
    methods[Symbol("ARS222MUSCL2(VK) diffuse")] = merge(base[Symbol("ARS222MUSCL2(VK)")],
        Dict{Symbol, Any}(:Grid_bc => BND_BCD(1 => FixedDirichlet(), 2 => diffuse_wall(p₂ / ρ₂))))
    varied = Dict{Symbol, Vector}(:Grid_Ns__1 => [100, 200, 400, 800])
    return SimulationConfig(shared, methods, collect(keys(methods)); varied = varied, reference = :exact_wall_reflection,
                            sources = [@__FILE__, joinpath(@__DIR__, "boundary_common.jl")])
end
