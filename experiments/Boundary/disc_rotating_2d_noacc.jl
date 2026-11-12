# Diagnostic variant of B7c (disc_rotating_2d) with tools/patches/slip_no_accel.jl: the slip wall without the wall
# acceleration term. A gas at rest around a disc rotating about its centre must stay at rest (the disc's surface does not
# move); with HyperCloud #20's pressure term it does not (retest 2026-11-13).
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))
isdefined(@__MODULE__, :SlipNoAcc) || Base.include(@__MODULE__, joinpath(@__DIR__, "..", "..", "tools", "patches", "slip_no_accel.jl"))

function get_config()
    d = FixedDirichlet()
    shared = bnd_shared(2, :tmax => 0.3, :Grid_domain => :shape,
                        :Grid_shape => "Cuboid((T(-1), T(-1)), (T(1), T(1))) - Moving(Tagged(Ball((T(0), T(0)), T(0.15)), 5), rotating(T(2)))",
                        :Grid_mins => (-1.0, -1.0), :Grid_maxs => (1.0, 1.0), :Grid_Ns => (100, 100),
                        :Grid_bc => BND_BCD(1 => d, 2 => d, 3 => d, 4 => d, 5 => MirrorBC(SlipNoAcc())),
                        bnd_uniform(2, bnd_cons(1.0, (0.0, 0.0), 1.0))..., :disc_radius => 0.15)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(100, 100), (200, 200)])
    return bnd_config(shared, BND_METHODS_MD; varied = varied, sources = [@__FILE__])
end
