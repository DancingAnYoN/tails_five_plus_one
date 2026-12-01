# Save radial profiles phi(r) (and Phi, Pi) at regular time intervals, for movies.
#   julia --project=. scripts/dump_profiles.jl [dr=0.1] [tmax=150] [rplot=150] [dt_frame=0.5] [outdir] [amplitude=1e-5]
using MMIEFD6, Printf
const E = MMIEFD6.Evolution
const T = MMIEFD6.Types

drv    = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 0.1
tmax   = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 150.0
rplot  = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 150.0
dtf    = length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : 0.5
outdir = length(ARGS) >= 5 ? ARGS[5] : "results/profiles"
amp    = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 1e-5

p = Config(rmax=700.0, dr=drv, cfl=0.10, tmax=tmax, output_dt=0.5, snapshot_dt=2.0,
           profile_stride=4, ko_strength=0.03, pulse_amplitude=amp, fixed_background=false)
r, u = MMIEFD6.InitialData.initial_data(p)
f = 0.0
MMIEFD6.BoundaryConditions.outer_projection!(u, f, p, r)
w = E.EvolutionWorkspace(u, r)
E.setup_vacuum_balance!(p, w.rhswork)
MMIEFD6.Constraints.project_hamiltonian!(u, f, p, r)
MMIEFD6.BoundaryConditions.outer_projection!(u, f, p, r)

mkpath(outdir)
idx = findall(x -> x <= rplot + 1e-9, r)
open(joinpath(outdir, "r.csv"), "w") do io
    foreach(x -> println(io, x), r[idx])
end
fio = open(joinpath(outdir, "phi_frames.csv"), "w")   # one row per frame: t,f,phi(r_1..r_n)
frame(t) = println(fio, join(vcat([t, f], u[idx, T.IFIELD]), ","))
t = 0.0; frame(t); next = dtf
while t < p.tmax - 1e-13
    global t, f, next
    fd = fdot_horizon(u, f, p); maxspeed = 1.0
    for i in eachindex(r)
        q = u[i, T.IA] * (r[i] + f) * u[i, T.IB]; b = (fd + q) / (1 + q)
        maxspeed = max(maxspeed, abs(1 - 2b))
    end
    # land exactly on frame times
    dt = min(MMIEFD6.MethodOfLines.cfl_dt(p.dr, p.cfl, maxspeed, p.tmax - t), next - t)
    f, _ = E.evolve_one_step!(u, f, dt, p, w)
    t += dt
    if t >= next - 1e-12
        frame(t); next += dtf
    end
end
close(fio)
@printf("done: %s  frames=%d  final f=%.3e\n", outdir, round(Int, tmax / dtf) + 1, f)
