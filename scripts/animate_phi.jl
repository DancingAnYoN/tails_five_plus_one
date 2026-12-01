# Evolve the 5+1 MMIEF system and record an animation of phi(r,t) against coordinate r.
#
#   julia --project=viz scripts/animate_phi.jl [amplitude=1e-10] [dr=0.1] [tmax=150] [rplot=150] [dt_frame=0.5] [out=results/phi_movie.mp4]
#
# Uses GLMakie (the viz environment) by default; set MAKIE_BACKEND=CairoMakie for headless machines.
# Top panel: phi(r,t) itself (linear). Bottom panel: log10|phi(r,t)|.
# Only the sampling/plotting is new here; the evolution is the package's own (evolve_one_step!).
using MMIEFD6, Printf
const BACKEND = Symbol(get(ENV, "MAKIE_BACKEND", "GLMakie"))
@eval using $BACKEND
const E = MMIEFD6.Evolution
const T = MMIEFD6.Types

arg(i, d) = length(ARGS) >= i ? parse(Float64, ARGS[i]) : d
amp, drv, tmax, rplot, dtf = arg(1, 1e-10), arg(2, 0.1), arg(3, 150.0), arg(4, 150.0), arg(5, 0.5)
out = length(ARGS) >= 6 ? ARGS[6] : "results/phi_movie.mp4"

# ---------------------------------------------------------------- evolution
function evolve_frames(amp, drv, tmax, rplot, dtf)
    p = Config(rmax=700.0, dr=drv, cfl=0.10, tmax=tmax, output_dt=0.5, snapshot_dt=2.0,
               profile_stride=4, ko_strength=0.03, pulse_amplitude=amp, fixed_background=false)
    r, u = MMIEFD6.InitialData.initial_data(p)
    f = 0.0
    MMIEFD6.BoundaryConditions.outer_projection!(u, f, p, r)
    w = E.EvolutionWorkspace(u, r)
    E.setup_vacuum_balance!(p, w.rhswork)
    MMIEFD6.Constraints.project_hamiltonian!(u, f, p, r)
    MMIEFD6.BoundaryConditions.outer_projection!(u, f, p, r)
    idx = findall(x -> x <= rplot + 1e-9, r)
    times = [0.0]; shifts = [f]; frames = [u[idx, T.IFIELD]]
    t = 0.0; next = dtf
    while t < p.tmax - 1e-13
        fd = fdot_horizon(u, f, p); maxspeed = 1.0
        @inbounds for i in eachindex(r)
            q = u[i, T.IA] * (r[i] + f) * u[i, T.IB]; b = (fd + q) / (1 + q)
            maxspeed = max(maxspeed, abs(1 - 2b))
        end
        dt = min(MMIEFD6.MethodOfLines.cfl_dt(p.dr, p.cfl, maxspeed, p.tmax - t), next - t)
        f, _ = E.evolve_one_step!(u, f, dt, p, w)
        t += dt
        if t >= next - 1e-12
            push!(times, t); push!(shifts, f); push!(frames, u[idx, T.IFIELD])
            next += dtf
        end
    end
    return r[idx], times, shifts, frames, p
end

@printf("Evolving: A=%.1e dr=%.3g tmax=%.0f ...\n", amp, drv, tmax)
r, times, shifts, frames, p = evolve_frames(amp, drv, tmax, rplot, dtf)
@printf("%d frames, final f=%.3e\n", length(frames), shifts[end])

# ---------------------------------------------------------------- animation
phimax = maximum(maximum(abs, fr) for fr in frames)
floorlog = log10(phimax) - 16              # roughly double-precision roundoff relative to the peak
logphi(fr) = [max(log10(abs(x) + 1e-300), floorlog) for x in fr]

fig = Figure(size=(1200, 820), fontsize=18)
ttl = Observable("")
Label(fig[0, 1], ttl, fontsize=22, halign=:left, tellwidth=false)
ax1 = Axis(fig[1, 1], ylabel="φ(r,t)", title=@sprintf("5+1 MMIEF scalar pulse, amplitude A = %.0e, dr = %.2g", amp, drv))
ax2 = Axis(fig[2, 1], xlabel="coordinate r   (horizon r_h = 2 at the left edge)", ylabel="log₁₀|φ(r,t)|")
y1 = Observable(frames[1]); y2 = Observable(logphi(frames[1]))
lines!(ax1, r, y1, color=:royalblue, linewidth=2)
lines!(ax2, r, y2, color=:royalblue, linewidth=2)
for ax in (ax1, ax2)
    vlines!(ax, [10.0, 30.0], color=:gray60, linestyle=:dot)
    xlims!(ax, r[1], r[end])
end
ylims!(ax1, -1.05phimax, 1.05phimax)
ylims!(ax2, floorlog, log10(phimax) + 0.5)
linkxaxes!(ax1, ax2)

mkpath(dirname(abspath(out)))
record(fig, out, eachindex(frames); framerate=20) do k
    y1[] = frames[k]; y2[] = logphi(frames[k])
    ttl[] = @sprintf("t = %6.1f    f(t) = %.2e", times[k], shifts[k])
end
println("saved ", out)
