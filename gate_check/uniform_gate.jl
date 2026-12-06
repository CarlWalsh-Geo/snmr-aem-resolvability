#!/usr/bin/env julia
# uniform_gate.jl -- the UNIFORM-WINDOW gate. One shard of trial conductances.
#
#   julia --project=. gate_check/uniform_gate.jl --col 3P --cs 0.05,0.1 \
#         --out gate_check/results/uniform_<stamp> --starts 1
#
# THE FORMULATION. For a trial conductance C the whole window is held at
# log10(C/L) and REMOVED from the unknowns; only the cells outside it are
# inverted. There is no constraint row, no linearisation of it and no
# projection, so the three things that failed in the constrained solver cannot
# occur: the achieved conductance is exactly C by construction. This is
# OccamCore's existing `ctype = :uniform`, so no solver code changes.
#
# Each value is solved down the ladder 10, 1, 0.1, 0.01, each rung warm-started
# from the last, with the stall rule (chi2 moving less than `chistall` over
# three accepted steps). A ladder whose chi2 is above 2x the threshold and
# whose last rung bought less than a factor of two stops early, marked
# REJECTED-FAR.
#
# EVERY MODEL IS SAVED, per value and per lambda2, so the report pages can show
# them. Record artefacts are never opened for writing.
using JLD2, Printf, LinearAlgebra, SparseArrays, Random, Statistics
const HERE = @__DIR__; const ROOT = normpath(joinpath(HERE, ".."))
cd(ROOT)
include(joinpath(ROOT, "src", "aem_setup.jl"))
include(joinpath(ROOT, "src", "occam_core.jl")); using .OccamCore
const SK = HiQGA.transD_GP.SkyTEM1DInversion

const ARG = Dict{String,String}()
let i=1; while i <= length(ARGS)
    startswith(ARGS[i],"--") && i < length(ARGS) ? (ARG[ARGS[i][3:end]]=ARGS[i+1]; i+=2) : (i+=1)
end end
arg(k,d) = get(ARG,k,d)

const COL    = arg("col","3P")
const CS     = parse.(Float64, split(arg("cs",""), ","))
const OUT    = arg("out","")
const NSTART = parse(Int, arg("starts","1"))
const SHARD  = arg("shard","1")
const LADDER = (10.0, 1.0, 0.1, 0.01)
# --lam2min, as in uniform_bisect.jl: run only rungs at least this smooth. Used
# to price a single conductance under the smooth-model rule without paying for
# the fine rungs. 0 is the whole ladder, the previous behaviour.
const LAM2MIN = parse(Float64, arg("lam2min", "0"))
isempty(OUT) && error("--out is required")
mkpath(OUT)

# --win and --stage0: see uniform_bisect.jl. Defaults are the paper's columns,
# so every committed invocation is unchanged.
function winof(col)
    haskey(ARG,"win") || return col in ("3P","3S") ? (7.5, 23.5) : (17.5, 33.5)
    v = parse.(Float64, split(ARG["win"], ","))
    length(v) == 2 || error("--win takes top,bot")
    v[1] < v[2] || error("--win top must be above bot, got $(ARG["win"])")
    (v[1], v[2])
end
const WIN = winof(COL)
const STAGE0 = arg("stage0", "outputs/synth_$COL/stage0_synth_$COL.jld2")
isfile(STAGE0) || error("no Stage 0 artefact at $STAGE0")
A = load(STAGE0)
ρ0 = fill(100.0, length(A["z"])); ρ0[A["z"] .< 0] .= 1e12
aem = SK.dBzdt(; timeslow=A["times_low"], ramplow=A["ramp_low"], zRxlow=A["z_rx"],
    zTxlow=A["z_tx"], timeshigh=A["times_high"], ramphigh=A["ramp_high"],
    zRxhigh=A["z_rx"], zTxhigh=A["z_tx"], rRx=A["r_rx"], rTx=A["r_tx"],
    z=copy(A["z"]), ρ=ρ0, lowpassfcs=A["lowpass_fc"], calcjacobian=true)
aem.dlow=copy(A["d_low"]); aem.dhigh=copy(A["d_high"])
aem.σlow=copy(A["sigma_low"]); aem.σhigh=copy(A["sigma_high"])
aem.selectlow=copy(A["select_low"]); aem.selecthigh=copy(A["select_high"])
aem.ndatalow=Int(A["ndata_low"]); aem.ndatahigh=Int(A["ndata_high"])
sg = vcat(aem.σlow[aem.selectlow], aem.σhigh[aem.selecthigh])
aem.W=sparse(Diagonal(1 ./ sg)); aem.res=zeros(length(sg))
aem.J=zeros(length(sg), length(aem.ρ)-1)

setbounds!(-3.0, 0.30103)
zall=A["zall"]; n=length(aem.ρ)-1; ndata=A["ndata"]
dzc=diff(vcat(0.0,collect(Float64,zall))); R=makeR1(n); m0=fill(-2.0,n)
wt,wb = WIN
ct=vcat(0.0,collect(Float64,zall)[1:end-1]); cb=collect(Float64,zall)
ov=[max(0.0,min(cb[i],wb)-max(ct[i],wt)) for i in 1:n]
fixidx=findall(>(1e-9),ov); dzeff=copy(dzc); dzeff[fixidx].=ov[fixidx]
const L = sum(dzeff[fixidx]); const LO, HI = getbounds()
const THR = ndata + 3.84; const FAR = 2*THR

@printf("uniform_gate  col=%s shard=%s  window %.1f-%.1f m (L=%.4f m)\n", COL, SHARD, wt, wb, L)
@printf("  threshold %.2f  bounds %.1e-%.4f S/m  ladder %s  starts %d\n",
        THR, 10.0^LO, 10.0^HI, string(LADDER), NSTART)
let run = [l for l in LADDER if l >= LAM2MIN - 1e-12]
    length(run) == length(LADDER) ||
        @printf("""  --lam2min %g: running %d of %d rungs, %s.
    Every chi2 below is an UPPER BOUND on the full ladder's, so a REJECT from
    this run is not a reject. The shard records lam2min and rungs_requested.\n""",
                LAM2MIN, length(run), length(LADDER), string(Tuple(run)))
end
flush(stdout)

rows = NamedTuple[]; models = Dict{String,Vector{Float64}}()

const SHARDFILE = joinpath(OUT, "shard_$(COL)_$(SHARD).jld2")
# SAVE AFTER EVERY VALUE, not once at the end. Ruled on 24 Nov after 3S's
# models were lost with the process that held them: a gate job writes what it
# has the moment it has it. A shard killed mid-list now leaves every value it
# finished, and the pipeline's shard-level resume skips a non-empty file.
function save_shard(rows, models)
    jldsave(SHARDFILE; col=COL, window=(top=WIN[1],base=WIN[2]), L=L, ndata=ndata,
        threshold=THR, ladder=collect(LADDER), bounds=[LO,HI], starts=NSTART,
        stage0=STAGE0,
        # WHAT LADDER ACTUALLY RAN. `ladder` is the ladder this script knows,
        # not the one it ran: with --lam2min only the rungs at or above that
        # value are solved. Two shards from 25 Nov 2026 -- shard_3S_conf3S and
        # shard_2Sv2_conf2Sv2 -- hold a SINGLE row at lambda2 = 10 while
        # advertising ladder = [10, 1, 0.1, 0.01] and complete = true, and
        # nothing in them says why. Neither a reader nor the report page can
        # tell a one-rung price from a four-rung one except by counting rows.
        #
        # It matters because the smoothest rung is systematically the worst:
        # on 3S at 0.506 S the ladder goes 52.49 -> 39.48 from lambda2 = 10 to
        # 0.01, a drop of 13.0, against a threshold of 45.84. A node priced on
        # lambda2 = 10 alone therefore has a chi2 that is an UPPER BOUND on
        # what the full ladder would achieve, so calling it REJECTED is unsafe
        # in the direction that narrows the band -- the same argument
        # run_aem_profile.jl makes for cells pinned on a model bound.
        lam2min=LAM2MIN, rungs_requested=[l for l in LADDER if l >= LAM2MIN - 1e-12],
        C=[r.C for r in rows], start=[r.start for r in rows],
        lambda2=[r.lambda2 for r in rows], chi2=[r.chi2 for r in rows],
        steps=[r.steps for r in rows], nfev=[r.nfev for r in rows],
        converged=[r.converged for r in rows], stalled=[r.stalled for r in rows],
        nbound=[r.nbound for r in rows], secs=[r.secs for r in rows],
        status=[r.status for r in rows], models=models,
        zall=collect(Float64,zall), complete=false)
end

for C in CS, st in 1:NSTART
    v = log10(C/L)
    if !(LO - 1e-12 <= v <= HI + 1e-12)
        @printf("  C=%.6g  uniform value %.4f is outside the bounds -- UNREACHABLE\n", C, v)
        push!(rows, (C=C, start=st, lambda2=NaN, chi2=NaN, steps=0, nfev=0,
                     converged=false, stalled=false, nbound=0, secs=0.0,
                     status="unreachable")); continue
    end
    Random.seed!(20261116 + 1000*st)
    m = st == 1 ? fill(-2.0, n) : (LO .+ (HI-LO) .* rand(n))
    # TWO REASONS A LADDER STOPS EARLY, AND THEY MEAN OPPOSITE THINGS.
    # `abandoned` used to carry both: a genuine REJECTED-FAR, where the misfit
    # is far above threshold and the last rung bought almost nothing, and a
    # solve that THREW, where the solver never ran at all. The summary line
    # then printed "[REJECTED-FAR]" for a MethodError -- read literally, a
    # crash reported as a scientific rejection. The stored row was always
    # honest (status="threw", chi2=NaN); the console and the exit status were
    # not. `reason` keeps them apart.
    prev = Inf; tot = 0.0; abandoned = false; reason = :none
    for l2 in LADDER
        l2 >= LAM2MIN - 1e-12 || continue
        t0 = time()
        # A SOLVE THAT THROWS MUST NOT TAKE THE SHARD WITH IT. 2Pv2 at 7.5 and
        # 8.9975 S died with "matrix contains Infs or NaNs" under the
        # constrained solver, and these node lists go to 28.45 S. The failure
        # is recorded as a status and the shard carries on; losing one value
        # is a data point, losing fourteen is an outage.
        local m2, chi, nf
        try
            m2, chi, _, nf = occam(aem, m, m0, R, ndata; fixidx=fixidx, fixval=v,
                                   mode=:map, ctype=:uniform, dz=dzeff, lambda2=l2,
                                   beta2=0.01, withH=false, info=true,
                                   nsteps=400, chistall=0.01)
            m = m2
        catch e
            el = time()-t0; tot += el
            msg = first(sprint(showerror, e), 60)
            @printf("  C=%-10.6g l2=%-6.2f SOLVE THREW: %s\n", C, l2, msg); flush(stdout)
            push!(rows, (C=C, start=st, lambda2=l2, chi2=NaN, steps=0, nfev=0,
                         converged=false, stalled=false, nbound=0, secs=el,
                         status="threw"))
            abandoned = true; reason = :threw; break
        end
        el = time()-t0; tot += el
        nb = count(j -> m[j] >= HI-1e-9 || m[j] <= LO+1e-9, 1:n)
        stat = nf.converged ? "converged" : get(nf,:stalled,false) ? "stall" :
               nf.nfev >= 1500 ? "budget" : "other"
        push!(rows, (C=C, start=st, lambda2=l2, chi2=chi, steps=nf.nacc, nfev=nf.nfev,
                     converged=nf.converged, stalled=get(nf,:stalled,false),
                     nbound=nb, secs=el, status=stat))
        models["$(C)_$(st)_$(l2)"] = copy(m)
        @printf("  C=%-10.6g l2=%-6.2f chi2 %-11.4f steps %-5d nfev %-6d %-10s bnd %-3d %.0fs\n",
                C, l2, chi, nf.nacc, nf.nfev, stat, nb, el); flush(stdout)
        if chi > FAR && prev/chi < 2.0
            @printf("  C=%-10.6g REJECTED-FAR after l2=%.2f (chi2 %.1f, last rung x%.2f)\n",
                    C, l2, chi, prev/chi)
            # RECORD the early stop as a status. It was only ever in the log,
            # so a reader of the artefact could not tell a heuristic abandon
            # from a finished solve, and UniformVerdict's "far" case could
            # never fire on real data.
            rows[end] = merge(rows[end], (status = "far",))
            abandoned = true; reason = :far; break
        end
        prev = chi
    end
    @printf("  C=%-10.6g start %d done in %.0f s%s\n\n", C, st, tot,
            reason === :far    ? "  [REJECTED-FAR]" :
            reason === :threw  ? "  [SOLVE THREW -- NOT a rejection]" : "")
    flush(stdout)
    save_shard(rows, models)
end

f = SHARDFILE
# `complete` MUST NOT BE TRUE WHEN A SOLVE THREW. Downstream readers
# (uniform_edges, pick_bracket, the report pages) take `complete` as licence to
# use the shard, and a NaN chi2 is indistinguishable from "did not fit" once
# the reason is gone. A shard carrying a throw is a partial result and now says
# so, with the count beside it.
const NTHREW = count(r -> r.status == "threw", rows)
jldsave(f; col=COL, window=(top=wt,base=wb), L=L, ndata=ndata, threshold=THR,
    stage0=STAGE0, complete=(NTHREW == 0), nthrew=NTHREW,
    # see save_shard: `complete` says no solve threw. It does NOT say the full
    # ladder ran. rungs_requested is what ran.
    lam2min=LAM2MIN, rungs_requested=[l for l in LADDER if l >= LAM2MIN - 1e-12],
    ladder=collect(LADDER), bounds=[LO,HI], starts=NSTART,
    C=[r.C for r in rows], start=[r.start for r in rows],
    lambda2=[r.lambda2 for r in rows], chi2=[r.chi2 for r in rows],
    steps=[r.steps for r in rows], nfev=[r.nfev for r in rows],
    converged=[r.converged for r in rows], stalled=[r.stalled for r in rows],
    nbound=[r.nbound for r in rows], secs=[r.secs for r in rows],
    status=[r.status for r in rows], models=models, zall=collect(Float64,zall))
println("wrote ", f)

# AND EXIT NON-ZERO. This run exited 0 with a shard written while every solve
# had thrown a MethodError, so a queue or a pipeline step reading the exit
# status saw success. Measured on a clone of main lacking occam_core's
# `chistall` keyword: "SOLVE THREW: MethodError: no method matching occam(...)"
# on the only trial value, shard written, exit 0. A gate that cannot solve must
# not report success.
if NTHREW > 0
    @printf("\nFAILED: %d of %d solves threw. `complete` is false and no edge may be\n", NTHREW, length(rows))
    @printf("taken from this shard. The first message above gives the cause.\n")
    exit(1)
end
