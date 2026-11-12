# Probe for finding 2b of reports/2026-11-12-boundary-tests.md: a 1-D ExtrapolationBC outflow drifted on CUDA (the particle
# next to it grew on uniform data) while the CPU stayed exact. Runs the acoustic case (experiments/Boundary/acoustic_wall_1d,
# the pulse far from the left end) for a short time with the ghosts kept, with several left-end conditions, on the given
# backends, and prints the left ghosts and first interior particles.
#     julia --project=env_bnd_cuda tools/probe_extrap1d.jl cpu,cuda [tmax]
using Logging, Printf
using HyperCloud, StaticArrays
global_logger(ConsoleLogger(stderr, Logging.Warn))
const BACKENDS = split(ARGS[1], ',')
"cuda" in BACKENDS && @eval using CUDACore
set_target_module!(Main); HyperCloud.CONFIG_ROOT_OVERWRITE[] = joinpath(@__DIR__, "..")
c = Base.include(Main, HyperCloud.resolve_config_path(Main, "acoustic_wall_1d")); c = Base.invokelatest(Main.get_config)
tmax = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 0.06
for be in BACKENDS
    be == "cpu" ? set_backend!(PolyesterBackend()) : set_backend!(KABackend(CUDABackend()))
    for (lbl, bc) in (("ExtrapolationBC(1)", ExtrapolationBC(1)), ("ExtrapolationBC(0)", ExtrapolationBC(0)), ("OutflowBC", OutflowBC()))
        p = HyperCloud.PDEStudioCore.assemble_params(c.shared, c.methods, Symbol("RK3MUSCL3(none,AR,MLS2)"))
        p[:Grid_Ns] = (800,); p[:tmax] = tmax; p[:snapshots] = 1; p[:remove_ghosts] = false; p[:T] = Float64
        p[:Grid_bc] = Dict{Int, AbstractBoundaryCondition}(1 => bc, 2 => slip_wall())
        d = Base.invokelatest(HyperCloud.run_direct_simulation, p)
        x = [q[1] for q in d.x[end]]; o = sortperm(x)
        @printf("%-5s %-19s t=%.3f  x / ρ of the 8 leftmost particles (ghosts x < 0):\n", be, lbl, d.t[end])
        println("      ", join((@sprintf("%.5f/%.9f", x[o[i]], d.u[end][o[i]][1]) for i in 1:8), "  "))
    end
end
