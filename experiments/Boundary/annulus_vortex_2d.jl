# B13: the steady potential vortex u_θ = Γ/r (Γ = 0.25: Mach 0.5 at the inner, 0.25 at the outer wall) between the static
# slip walls r = 0.5 (tag 2) and r = 1 (tag 1), isentropic with the Bernoulli pressure (exact_annulus_vortex, also the IC).
# Curved static walls: the mirror's even pressure misses ∂p/∂n = ρu_t²/R (not covered by the wall acceleration of #45).
# Box [-1, 1]², N per axis, jittered, t = 2 (a third of a revolution at the inner wall).
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))

function get_config()
    shape = "Ball((T(0), T(0)), T(1)) - Tagged(Ball((T(0), T(0)), T(0.5)), 2)"
    shared = bnd_shared(2, :tmax => 2.0, :Grid_domain => :shape, :Grid_shape => shape, :Grid_mins => (-1.0, -1.0),
                        :Grid_maxs => (1.0, 1.0), :Grid_Ns => (50, 50),
                        :Grid_bc => BND_BCD(1 => slip_wall(), 2 => slip_wall()),
                        :IC_name => :bnd_vortex, :IC_gamma => 0.25, :IC_rout => 1.0, :vortex_gamma => 0.25, :vortex_rout => 1.0)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(50, 50), (100, 100), (200, 200), (400, 400)])
    return bnd_config(shared, [BND_SMOOTH_METHODS; BND_METHODS_MD]; varied = varied, reference = :exact_annulus_vortex,
                      sources = [@__FILE__])
end
