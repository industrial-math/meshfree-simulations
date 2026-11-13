# B15: the Mach 3 forward-facing step (experiments/Mach3Step) on a shape domain with the new slip walls (MirrorBC(SlipWall))
# instead of its custom domain and walls (nearest-donor copy with the normal momentum flipped). Same methods and parameters
# (taken from euler_2d_mach3step). The step's convex corner (0.6, 0.2) has ghosts behind two faces. The shape string uses
# a closure for the step's tags (Tagged(…, t -> t + 4): front face 5, top 8). Compared with the old walls at t = 4.
isdefined(@__MODULE__, :euler_2d_mach3step) || Base.include(@__MODULE__, joinpath(@__DIR__, "..", "Mach3Step", "Mach3Step.jl"))

function get_config()
    c = euler_2d_mach3step()
    w = slip_wall()
    c.shared[:Grid_domain] = :shape
    c.shared[:Grid_shape] = "Cuboid((T(0), T(0)), (T(3), T(1))) - Tagged(Cuboid((T(0.6), T(-1)), (T(4), T(0.2))), t -> t + 4)"
    delete!(c.shared, :Grid_bc_map)
    c.shared[:Grid_bc] = Dict{Int, AbstractBoundaryCondition}(1 => FixedDirichlet(), 2 => OutflowBC(), 3 => w, 4 => w,
                                                             5 => w, 6 => w, 7 => w, 8 => w)
    c.shared[:Grid_Ns] = (240, 80)
    empty!(c.defaults); append!(c.defaults, Symbol.(["RK2MUSCL2(VK)", "RK3MUSCL3(EPD1)"]))
    push!(c.sources, @__FILE__)
    return c
end
