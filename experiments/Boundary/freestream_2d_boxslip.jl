# Diagnostic variant of B10a (freestream_2d) with tools/patches/box_slip_wall.jl: the slip walls get the axis normal of
# their face instead of the corner normal behind the corners. The uniform flow is then preserved exactly (on the CPU in
# Float64 to round-off), which makes it a precision probe for the device runs.
isdefined(@__MODULE__, :BND_METHODS) || Base.include(@__MODULE__, joinpath(@__DIR__, "boundary_common.jl"))
isdefined(@__MODULE__, :BoxSlip) || Base.include(@__MODULE__, joinpath(@__DIR__, "..", "..", "tools", "patches", "box_slip_wall.jl"))

function get_config()
    shared = bnd_shared(2, :tmax => 0.5, :Grid_domain => :rectangular, :Grid_mins => (0.0, 0.0), :Grid_maxs => (1.0, 0.25),
                        :Grid_Ns => (100, 25),
                        :Grid_bc => BND_BCD(1 => FixedDirichlet(), 2 => ExtrapolationBC(1), 3 => MirrorBC(BoxSlip()),
                                            4 => MirrorBC(BoxSlip())),
                        bnd_uniform(2, bnd_cons(1.0, (1.0, 0.0), 1.0))...)
    varied = Dict{Symbol, Vector}(:Grid_Ns => [(100, 25), (200, 50), (400, 100)])
    return bnd_config(shared, BND_METHODS_MD; varied = varied, sources = [@__FILE__])
end
