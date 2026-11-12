# B1: a gas (ρ, u, p) = (1, 1, 1) moving against a static slip wall at x = 1 (MirrorBC(SlipWall)), inflow held at x = 0
# (FixedDirichlet). A shock reflects from the wall and leaves the gas at rest at the Rankine–Hugoniot state
# (exact_wall_reflection). Jittered cloud (0.2), t = 0.4. Checks: plateau, shock position, L1 order, inflow mass balance
# (mass(t) = mass(0) + ρu t).
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    shared = bnd_shared(1, :tmax => 0.4, :Grid_domain => :rectangular, :Grid_mins => (0.0,), :Grid_maxs => (1.0,),
                        :Grid_Ns => (200,), :Grid_bc => BND_BCD(1 => FixedDirichlet(), 2 => slip_wall()),
                        bnd_uniform(1, bnd_cons(1.0, (1.0,), 1.0))..., :wall_x => 1.0)
    varied = Dict{Symbol, Vector}(:Grid_Ns__1 => [100, 200, 400, 800, 1600])
    return bnd_config(shared, BND_METHODS; varied = varied, reference = :exact_wall_reflection, sources = [@__FILE__])
end
