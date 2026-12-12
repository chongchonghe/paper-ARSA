# A closed system in which the reduction factor phi of the ARSA changes repeatedly in space and in time (the
# referee's request, OJA round 1). A periodic sine pattern of temperature, T from T_lo to 2 T_lo, M = 4
# wavelengths in a box of N = 256 cells (64 cells per wavelength), in pressure balance, is carried by a uniform
# flow v = 1e8 cm/s (v/c = 3.3e-3) for NCYC wavelengths. The constant opacity sets the cell optical depth tau_c
# from TAU_COLD in the cold gas to about TAU_COLD/2 in the hot gas, so that for TAU_COLD near the threshold of
# eq:tau_one every cell switches between phi = 1 and phi < 1 each time a wavelength passes it. The box is closed,
# so the RHD equations conserve the total energy W = sum (rho e + rho v^2/2 + E) exactly.
#
# The scan: h/phi0 at the hot peak in HR (T_lo set by it; h = 4 a T^3/(rho c_v)), TAU_COLD in TAUS, phi0 = 0.03;
# for each case the RSLA and the ARSA at the RSLA step (C_r = 3 nu0 = 0.9 sqrt3, as in every test of the paper),
# and the reference chat = c at nu = 0.4. Also the case STEPCASE with the RSLA and the ARSA at 1/2 and 1/4 of
# the RSLA step, to separate the error of the model from that of the time step.
#
# Within a radiation sub-step phi is fixed and the scheme conserves Q = sum (rho e + rho v^2/2 + E/phi) to
# round-off; at the start of the next sub-step phi is recomputed, the state does not change, W does not change,
# and Q jumps by sum E Delta(1/phi). So Q(t) - Q(t1) is the sum of these jumps (and of any floors), with t1 the
# end of the first step (the first sub-step replaces the phi0 that the run starts with). It is evaluated with
# the phi of the last sub-step of each hydro step, which telescopes. The momentum analogues use F/c^2.
#
# Writes data/cyclic_pattern.csv: one row per run and cycle (wavelength traveled): case (hr, tau_cold), run
# (rsla, arsa, ref), step (radiation step relative to the RSLA step; 1 for ref means its own nu = 0.4), cycle,
# l1 (relative L1 error of T against the reference at the same time), dmean (mean of T minus that of the
# reference, in T_lo), amp and phase (amplitude in T_lo and phase in cells of the m = 4 Fourier mode of T),
# dW_th and dQ_th (W - W(0) and Q - Q(t1), in units of the initial thermal energy of the gas), dW_rad and dQ_rad
# (the same in units of the initial radiation energy), dP (change of the total momentum rho v + F/c^2 relative to
# its initial value), nphi1 (cells at phi = 1 of the 256 in x), phimin, phimax; and
# data/cyclic_pattern_profiles.csv: T/T_lo of every run at the end. run_all.sh saves the printout in
# data/cyclic_pattern.txt. Runs as NWORK single-threaded worker processes (environment variable, default 14);
# there are 40 runs: 12 references of about 100 min each, 28 others of a few minutes; about 2 h with 14 workers,
# about 100 min with NWORK=40. logs/cyclic_pattern.progress shows each run as it ends.
#
#   ./run_all.sh cyclic_pattern      (or: julia --project=. src/sim_cyclic_pattern.jl; NWORK=40 ./run_all.sh ...)
using Distributed, Printf
const NWORK = parse(Int, get(ENV, "NWORK", "14"))   # worker processes; 40 runs all the jobs at once
addprocs(NWORK; exeflags=`--project=$(Base.active_project()) -t 1`)
const SRC = @__DIR__
@everywhere workers() const SRC = $SRC

@everywhere using Honghu, Printf                   # before the block: its macros must exist when it is parsed
@everywhere begin
const CGS = Honghu.CGS
const MU, GAMMA = 2.33 * CGS.m_u, 5 / 3
const CV = CGS.k_B / (MU * (GAMMA - 1))
const N, NT, M, DX = 256, 2, 4, 2.0                 # cells in x, in y and z; wavelengths; cell size [cm]
const L = N * DX; const LAM = L / M
const PHI0, V, RHO_LO = 0.03, 1e8, 1.2
const NCYC = parse(Int, get(ENV, "NCYC", "200"))    # wavelengths traveled; set lower only for a quick check
const CR, CR_REF = 0.9 * sqrt(3), 1.2               # C_r = 3 nu0: RSLA step (nu0 = 0.9/sqrt3); reference nu = 0.4
const HR = (0.03, 0.1, 0.3, 1.0)                    # h/phi0 at the hot peak
const TAUS = (3.0, 5.0, 10.0)                       # tau_c of the cold gas
const STEPCASE, STEPS = (0.3, 5.0), (0.5, 0.25)
const PROGRESS = joinpath(SRC, "..", "logs", "cyclic_pattern.progress")

# T_lo such that h = HR phi0 at the hot peak (T = 2 T_lo, rho about RHO_LO/2), kappa such that tau_c = tau in the cold gas
Tlo_of(hr) = cbrt(hr * PHI0 * (RHO_LO / 2) * CV / (4 * CGS.a_rad)) / 2
kappa_of(tau) = tau / (RHO_LO * DX)
Tprof(x, Tlo) = Tlo * (1.5 + 0.5 * sin(2pi * x / LAM))
rhoprof(x, Tlo) = (T = Tprof(x, Tlo);
    RHO_LO * Tlo / T + (CGS.a_rad * MU / (3 * CGS.k_B)) * (Tlo^4 / T - T^3))     # gas + radiation pressure balance
hratio(T, rho) = 4 * CGS.a_rad * T^3 / (rho * CV)

function make(hr, tau, run, step)
    lim, phi0, cfl = run == :ref ? (ConstantChat(), 1.0, CR_REF) :
                     (run == :arsa ? StabilityBound() : ConstantChat(), PHI0, CR * step)
    rad = RadiationPhysics(; c=CGS.c_light, chat=phi0 * CGS.c_light, a_rad=CGS.a_rad, k_B=CGS.k_B,
                           beta_order=1, chat_limiter=lim, opacity=ConstantOpacity(kappa_of(tau)))
    sim = Simulation(; n=(N, NT, NT), xlo=(0.0, 0.0, 0.0), xhi=(L, NT * DX, NT * DX),
                     eos=IdealGas(; gamma=GAMMA, cv=CV), radiation=rad, boundaries=Boundaries(Periodic()),
                     cfl=0.8, cfl_radiation=cfl)
    Tlo = Tlo_of(hr)
    set_initial_conditions!(sim) do x, y, z
        (rho=rhoprof(x, Tlo), vx=V, T=Tprof(x, Tlo), Erad=CGS.a_rad * Tprof(x, Tlo)^4, Fx=0.0)
    end
    sim
end

# W, Q, total momentum, thermal energy of the gas, radiation energy (sums over the box, times the cell volume)
function ledgers(s)
    g = s.grid; c = s.radiation.c
    W = Q = P = Eth = Er = 0.0
    for k in g.lo[3]:g.hi[3], j in g.lo[2]:g.hi[2], i in g.lo[1]:g.hi[1]
        rho = s.U[Honghu.IRHO, i, j, k]; mx = s.U[Honghu.IMX, i, j, k]; e = s.U[Honghu.IEGAS, i, j, k]
        E = s.R[Honghu.gbase(1)+Honghu.IERAD, i, j, k]; Fx = s.R[Honghu.gbase(1)+2, i, j, k]
        W += e + E; Q += e + E * c / s.rw.chat[1, i, j, k]; P += mx + Fx / c^2
        Eth += e - mx^2 / (2rho); Er += E
    end
    dV = Honghu.cellvolume(g)
    (W=W * dV, Q=Q * dV, P=P * dV, Eth=Eth * dV, Er=Er * dV)
end

function mode4(T)                                   # amplitude and phase [cells] of the m = M Fourier mode
    k = 2pi * M / N
    z = sum((T[i] - sum(T) / N) * cis(-k * (i - 1)) for i in 1:N) * 2 / N
    abs(z), angle(z) / k
end

function onerun(hr, tau, run, step)
    t0 = time()
    s = make(hr, tau, run, step)
    g = s.grid; Tlo = Tlo_of(hr)
    a = ledgers(s); Q1 = Ref(NaN)
    cb = s -> (isnan(Q1[]) && (Q1[] = ledgers(s).Q); true)
    hist = []; prof = []
    phimin, phimax = Inf, -Inf
    for k in 0:NCYC
        k > 0 && run!(s; tmax=k * LAM / V, verbose=false, callback=cb)
        b = ledgers(s); T = gas_temperature(s)[:, 1, 1] ./ Tlo
        ph = view(s.rw.chat, 1, g.lo[1]:g.hi[1], g.lo[2], g.lo[3]) ./ s.radiation.c
        k > 0 && (phimin = min(phimin, minimum(ph)); phimax = max(phimax, maximum(ph)))
        dQ = k == 0 ? 0.0 : b.Q - Q1[]
        push!(hist, (cycle=k, dW_th=(b.W - a.W) / a.Eth, dQ_th=dQ / a.Eth, dW_rad=(b.W - a.W) / a.Er,
                     dQ_rad=dQ / a.Er, dP=(b.P - a.P) / a.P, nphi1=count(ph .> 0.999), phimin=minimum(ph),
                     phimax=maximum(ph)))
        push!(prof, T)
    end
    f = Base.Filesystem.open(PROGRESS, Base.JL_O_WRONLY | Base.JL_O_CREAT | Base.JL_O_APPEND, 0o644)
    write(f, @sprintf("%s  h/phi0 %g tau %g %s step %g: %d sub-steps, %.0f s\n",
                      Libc.strftime("%H:%M:%S", time()), hr, tau, run, step, s.diag.rad_substeps, time() - t0))
    close(f)
    (; hist, prof, sub=s.diag.rad_substeps, phimin, phimax, Eth0=a.Eth, Er0=a.Er)
end
end

# the jobs: the references first (the longest), then the RSLA and the ARSA
jobs = [(hr, tau, :ref, 1.0) for hr in HR for tau in TAUS]
append!(jobs, [(hr, tau, r, 1.0) for hr in HR for tau in TAUS for r in (:rsla, :arsa)])
append!(jobs, [(STEPCASE..., r, st) for st in STEPS for r in (:rsla, :arsa)])
mkpath(dirname(PROGRESS)); rm(PROGRESS; force=true)
out = pmap(j -> onerun(j...), jobs)
res = Dict(j => o for (j, o) in zip(jobs, out))

@printf("phi0 = %g, v/c = %.3g (chat/v = %.3g), %d cells, %d wavelengths of %g cells, %d wavelengths traveled; RSLA step C_r = %.4g, reference nu = 0.4\n",
        PHI0, V / CGS.c_light, PHI0 * CGS.c_light / V, N, M, N ÷ M, NCYC, CR)
rows = String[]; profrows = String[]
for hr in HR, tau in TAUS
    Tlo = Tlo_of(hr); xs = [(i - 0.5) * DX for i in 1:N]
    T0 = Tprof.(xs, Tlo); r0 = rhoprof.(xs, Tlo); h = hratio.(T0, r0); tc = kappa_of(tau) .* r0 .* DX
    thr = 2 * (sqrt(3) - PHI0 * sqrt(3)) * PHI0 ./ ((1 .+ h) .* (PHI0 .- h ./ (1 .+ h)))   # eq:tau_one, beta = 1, nu0 = 1/sqrt3
    @printf("\n== h/phi0 at the hot peak %g, tau_c of the cold gas %g: T_lo = %.4g K, kappa = %.4g cm^2/g, h in [%.3g, %.3g], tau_c in [%.3g, %.3g], tau_thresh in [%.3g, %.3g], cells with tau_c > tau_thresh at the start: %d/%d ==\n",
            hr, tau, Tlo, kappa_of(tau), extrema(h)..., extrema(tc)..., extrema(thr)..., count(tc .> thr), N)
    ref = res[(hr, tau, :ref, 1.0)]
    steps = (hr, tau) == STEPCASE ? (1.0, STEPS...) : (1.0,)
    for st in steps, run in (:rsla, :arsa)
        o = res[(hr, tau, run, st)]
        for (k, r) in enumerate(o.hist)
            T, Tr = o.prof[k], ref.prof[k]
            l1 = sum(abs, T .- Tr) / sum(Tr)
            a, p = mode4(T); ar, pr = mode4(Tr)
            push!(rows, @sprintf("%g,%g,%s,%g,%d,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%d,%.4g,%.4g",
                                 hr, tau, run, st, r.cycle, l1, sum(T) / N - sum(Tr) / N, a, mod(p - pr + N / 2M, N / M) - N / 2M,
                                 r.dW_th, r.dQ_th, r.dW_rad, r.dQ_rad, r.dP, r.nphi1, r.phimin, r.phimax))
        end
        err(k) = sum(abs, o.prof[k] .- ref.prof[k]) / sum(ref.prof[k])
        e = o.hist[end]
        @printf("  %-4s step %-4g phi in [%.3g, %.3g], sub-steps %d; L1(T) after 25/50/100/200 wavelengths %.3g%% %.3g%% %.3g%% %.3g%%; at the end: max |W - W0| over the run %.3g, Q - Q(t1) %+.3g (thermal energy), %+.3g (radiation energy); momentum %+.2e\n",
                run, st, o.phimin, o.phimax, o.sub, (100err(min(k, NCYC) + 1) for k in (25, 50, 100, 200))...,
                maximum(abs(r.dW_th) for r in o.hist), e.dQ_th, e.dQ_rad, e.dP)
        foreach(T -> push!(profrows, @sprintf("%g,%g,%s,%g,%.7g", hr, tau, run, st, T)), o.prof[end])
    end
    @printf("  ref  sub-steps %d; max |W - W0| over the run %.3g of the thermal energy; amplitude of T at 0/50/200 wavelengths %.3g %.3g %.3g T_lo\n",
            ref.sub, maximum(abs(r.dW_th) for r in ref.hist), (mode4(ref.prof[min(k, NCYC) + 1])[1] for k in (0, 50, 200))...)
    foreach(T -> push!(profrows, @sprintf("%g,%g,ref,1,%.7g", hr, tau, T)), ref.prof[end])
end

open(joinpath(SRC, "..", "data", "cyclic_pattern.csv"), "w") do io
    println(io, "hr,tau_cold,run,step,cycle,l1,dmean,amp,phase,dW_th,dQ_th,dW_rad,dQ_rad,dP,nphi1,phimin,phimax")
    foreach(r -> println(io, r), rows)
end
open(joinpath(SRC, "..", "data", "cyclic_pattern_profiles.csv"), "w") do io
    println(io, "hr,tau_cold,run,step,T_Tlo")
    foreach(r -> println(io, r), profrows)
end
println("\nwrote data/cyclic_pattern.csv and data/cyclic_pattern_profiles.csv")
