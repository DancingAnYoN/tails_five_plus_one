# Record the scalar field at a fixed *coordinate* radius r (not fixed areal radius J=r+f).
# Same evolution as run_evolution (standard settings); only the sampling differs.
#   julia --project=. scripts/sample_fixed_r.jl [r_obs=10] [tmax=350] [outfile] [dr=0.25] [rmax=700] [every=1]
using MMIEFD6, Printf
const E = MMIEFD6.Evolution
const T = MMIEFD6.Types

robs = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 10.0
tmax = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 350.0
out  = length(ARGS) >= 3 ? ARGS[3] : "results/phi_fixed_r$(round(Int,robs)).csv"
drv  = length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : 0.25
rmx  = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 700.0
every = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 1

p = Config(rmax=rmx, dr=drv, cfl=0.10, tmax=tmax, output_dt=0.5, snapshot_dt=2.0,
           profile_stride=4, ko_strength=0.03, pulse_amplitude=1e-5, fixed_background=false)
r, u = MMIEFD6.InitialData.initial_data(p)
f = 0.0
MMIEFD6.BoundaryConditions.outer_projection!(u, f, p, r)
w = E.EvolutionWorkspace(u, r)
E.setup_vacuum_balance!(p, w.rhswork)
MMIEFD6.Constraints.project_hamiltonian!(u, f, p, r)
MMIEFD6.BoundaryConditions.outer_projection!(u, f, p, r)

# 4-point Lagrange interpolation at fixed coordinate r (exact if r_obs is a grid point)
function at_r(u, r, x, col, h)
    n = length(r); i0 = clamp(floor(Int, (x - r[1]) / h), 1, n - 3); s = 0.0
    for j in i0:i0+3
        wgt = 1.0
        for k in i0:i0+3
            k != j && (wgt *= (x - r[k]) / (r[j] - r[k]))
        end
        s += wgt * u[j, col]
    end
    return s
end

mkpath(dirname(out))
io = open(out, "w")
println(io, "t,f,J_obs,phi,Phi,Pi")
rec(t) = @printf(io, "%.10e,%.10e,%.10e,%.16e,%.16e,%.16e\n", t, f, robs + f,
                 at_r(u, r, robs, T.IFIELD, p.dr), at_r(u, r, robs, T.IPHI, p.dr), at_r(u, r, robs, T.IPI, p.dr))
t = 0.0; step = 0; rec(t); t0 = time()
while t < p.tmax - 1e-13
    global t, f, step
    fd = fdot_horizon(u, f, p); maxspeed = 1.0
    for i in eachindex(r)
        q = u[i, T.IA] * (r[i] + f) * u[i, T.IB]; b = (fd + q) / (1 + q)
        maxspeed = max(maxspeed, abs(1 - 2b))
    end
    dt = MMIEFD6.MethodOfLines.cfl_dt(p.dr, p.cfl, maxspeed, p.tmax - t)
    f, _ = E.evolve_one_step!(u, f, dt, p, w)
    t += dt; step += 1
    (step % every == 0 || t >= p.tmax - 1e-13) && rec(t)
    step % 20000 == 0 && (@printf("t=%.3f  f=%.3e  wall=%.0fs\n", t, f, time() - t0); flush(stdout); flush(io))
end
close(io)
@printf("done: %s  final f=%.3e\n", out, f)
