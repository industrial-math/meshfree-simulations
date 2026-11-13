# B14: Stokes' first problem for the 2-D BGK model: a gas at rest (ρ = 1, θ = 1) above a diffuse wall at y = 0 that slides at
# U = 0.1 along x from t = 0 (DiffuseWall with a tangential wall velocity); near the Euler limit (τ = 1e-3, ν = τθ) the
# Navier–Stokes solution u = U erfc(y / 2√(νt)) (exact_stokes_layer), δ = 2√(νt) = 0.045 at t = 0.5. Periodic in x (the strip
# [0, 0.05]), specular wall at y = 0.5 (far). 12 × 12 uniform velocities up to 5, ARS222 IMEX, jittered.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))
module _bgk_stokes_Base
    using HyperCloud, StaticArrays
    Base.include(@__MODULE__, joinpath(@__DIR__, "..", "BGK", "bgk_sod.jl"))
end

function get_config()
    shared = Dict{Symbol, Any}(
        :PDE_name => :bgk, :PDE_D => 2, :PDE_gamma => BND_GAMMA, :PDE_Nv => 12, :PDE_vmax => 5.0,
        :PDE_velocity_grid => :uniform, :PDE_tau => 1e-3, :T => Float64,
        :sim_func_name => :run_bgk_simulation, :tmax => 0.5, :snapshots => 10,
        :Grid_domain => :rectangular, :Grid_mins => (0.0, 0.0), :Grid_maxs => (0.05, 0.5), :Grid_Ns => (10, 100),
        :Grid_periodic => (true, false),
        :Grid_bc => BND_BCD(3 => diffuse_wall(1.0; velocity = (0.1, 0.0)), 4 => slip_wall()),
        :Grid_randomness_factor => (0.2, 0.2), :Grid_seed => 7, :Grid_mover => :none,
        :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
        bnd_uniform(2, bnd_cons(1.0, (0.0, 0.0), 1.0))..., :wall_speed => 0.1, :Time_CFL => 0.2)
    base = _bgk_stokes_Base.get_config().methods
    methods = Dict{Symbol, Dict{Symbol, Any}}(Symbol(m) => base[Symbol(m)] for m in ("ARS222MUSCL2(VK)", "ARS222MUSCL2(EPD2)"))
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(10, 100), (20, 200), (40, 400)])
    return SimulationConfig(shared, methods, collect(keys(methods)); varied = varied, reference = :exact_stokes_layer,
                            sources = [@__FILE__, joinpath(@__DIR__, "boundary_common.jl")])
end
