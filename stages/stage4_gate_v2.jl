# stage4_gate_v2.jl -- Stage 4 of the Section 3 workflow, config-driven.
#
#   julia --project=. stage4_gate_v2.jl --config ../configs/synth_3P.toml
#
# Supersedes stage4_gate.jl, which is kept as the record of the superseded
# numbers. Four things differ.
#
# 1. NO TRUTH IS READ. stage4_gate.jl found the aquifer by scanning the truth
#    file's unit labels for the string "AQUIFER" and trimming 3 m off each end.
#    That is the truth firewall broken in the most consequential place in the
#    workflow: the gate was told where the water is. The window now comes from
#    STAGE 3, which derived it from the SNMR draws, and the AEM data comes from
#    the sealed Stage 0 artefact. Neither reads the column.
#
# 2. PARTIAL CELLS ARE OVERLAP-TRUNCATED, so the forced quantity is exactly the
#    conductance of the Stage 3 window. The AEM grid is log-spaced and its cells
#    do not align with any window: forcing whole cells made a nominal 10.0 m
#    unit carry 8.82 m of support. The constraint row uses an EFFECTIVE dz --
#    the overlap of each cell with the window -- so the support equals the
#    window to machine precision. Asserted below.
#
# 3. THE GRID RUNS TO THE MODEL BOUNDS and admissibility is enforced per node,
#    as the brief specifies, rather than by narrowing the grid. Nodes near the
#    bounds cannot satisfy the constraint (measured: 11 cells pinned and the
#    achieved conductance out by a factor of 9 at the extreme) and are excluded,
#    not normalised over.
#
# 4. TWO OUTPUTS, NOT ONE.
#    (a) PROFILE BAND. chi2 <= N + 3.84 referenced to the TARGET misfit N, edges
#        located by bisection. The upper edge converts to a clay-free salinity
#        through theta (SNMR draws) and m (prior): the DATA-ONLY BOUND, the one
#        number here that owes nothing to the clay prior.
#    (b) BAYESIAN CURVE. Laplace-corrected integrated likelihood,
#          log L(C) = -Phi*/2 - 1/2 logdet(Z'HZ) + 1/2 logdet(Z'PZ),
#        lambda-hat by ML-II, p(C) under a flat-in-log-C prior, and
#        P(TDS on the wrong side of X) integrating theta over the draws and m
#        over its prior. Delta is the MAXIMUM change in that P across
#        lambda-hat/10, lambda-hat, lambda-hat x10 AND across dropping one node
#        at each end of the grid. Delta <= tol -> data-carried, else
#        prior-carried.
using JLD2, Statistics, Printf, LinearAlgebra, Random, TOML, SparseArrays
const HERE = @__DIR__
const ROOT = normpath(joinpath(HERE, ".."))
include(joinpath(ROOT, "src", "config.jl")); using .SiteConfig
include(joinpath(ROOT, "src", "runout.jl")); using .RunOut
include(joinpath(ROOT, "src", "aem_setup.jl"))
include(joinpath(ROOT, "src", "occam_core.jl")); using .OccamCore
# The validated edge search, unit-tested against an injected mock solver in
# test/test_edgefinder.jl. Stage 4 wraps it rather than carrying a second
# implementation; the one it used to carry had both of the bugs that module
# exists to prevent.
include(joinpath(ROOT, "gate_check", "edgefinder.jl")); using .EdgeFinder
const SK = HiQGA.transD_GP.SkyTEM1DInversion

const ARG = Dict{String,String}()
let i = 1
    while i <= length(ARGS)
        startswith(ARGS[i], "--") && i < length(ARGS) ? (ARG[ARGS[i][3:end]] = ARGS[i+1]; i += 2) : (i += 1)
    end
end
const CFGPATH = get(ARG, "config", "")
isempty(CFGPATH) && error("usage: stage4_gate_v2.jl --config <path>")
const NPTS_OVERRIDE = parse(Int, get(ARG, "npts", "0"))
# --nptsc sizes the COARSE pass on its own. The coarse pass has to find at least
# two reachable nodes or the fine grid cannot be bracketed, and three nodes
# spanning 0.001-2 S/m found exactly one on 2P. So a two_pass smoke cannot take
# its fine node count for both passes; it needs a coarse grid fine enough to
# land inside the reachable range. Added 20 Nov after that smoke failed.
const NPTSC_OVERRIDE = parse(Int, get(ARG, "nptsc", "0"))
# --dexfine sets the FINE grid's spacing directly, in dex, instead of leaving it
# to fall out of a node count across a reachable range whose width is not known
# until PASS 1 has run. Asked for on 21 Nov, after 3P's release run put its edge
# at 0.3399 S against gate_check's 0.4320 S on a 0.1100 dex grid: a coarser warm
# chain over-reports chi2 near the edge, which the file's own measurement already
# showed (47.878 at 0.1 dex against 42.943 at 0.05 dex, across the threshold).
const DEXFINE = parse(Float64, get(ARG, "dexfine", "0"))
# A FULL 0.05 dex grid over a 1.5 dex reachable range is 32 nodes against 15,
# and 3P's own timings put that near 22 h for one column before two contend.
# Ruled 21 Nov: keep the 15-node grid and refine to --refinedex only within
# --refinehalf of each edge the first bisection finds, then bisect again on the
# enriched set. Both default off, so nothing changes unless they are passed.
const REFINEDEX  = parse(Float64, get(ARG, "refinedex", "0"))
const REFINEHALF = parse(Float64, get(ARG, "refinehalf", "0.3"))
# A SMOKE MUST NAME ITS OWN OUTPUT DIRECTORY, under a scratch path. On 20 Nov a
# three-node smoke launched with --config configs/synth_2P.toml inherited that
# config's output directory and, finishing after the production run, overwrote
# an eleven-hour result. Node counts are what make a run a smoke, so they are
# what triggers the requirement.
const OUTDIR_OVERRIDE = get(ARG, "outdir", "")
if (NPTS_OVERRIDE > 0 || NPTSC_OVERRIDE > 0)
    isempty(OUTDIR_OVERRIDE) && error("""
        --npts/--nptsc make this a SMOKE, and a smoke must not write where a
        production run writes. Pass --outdir <path containing "scratch">.""")
    occursin("scratch", OUTDIR_OVERRIDE) || error("""
        --outdir must be under a scratch path, got: $OUTDIR_OVERRIDE
        A smoke's output never belongs beside a result.""")
end

# THE RELEASE LAMBDA-SQUARED SET IS FIXED, both sweep directions. Decided during
# validation and in the record; it is NOT a ladder built around lambda-hat.
#
# The band is the MINIMUM chi2 over the set subject to the forced conductance, so
# heavier smoothing can only narrow it -- a larger lambda2 cannot reach a lower
# misfit at a given conductance. The validated edges were found at the light end:
# on 2P the winning solve at 6.3697 S was a cold start at lambda2 = 0.01.
#
# A lambda-hat ladder got this wrong on 18 Nov. With lambda-hat = 100 on 2P the
# ladder was {10, 100, 1000}, which never tries lambda2 below 10, and the upper
# edge came out at 5.8863 S against the validated 6.3697-7.1469 S -- 0.034 dex
# low, from a set that shared only one value with the validated one. lambda-hat
# belongs to the evidence calculation, not to the band.
const LAM_SET = [0.01, 0.1]
# Tier F reuses lambda-hat from tier P: the ladder is 7 unconstrained solves per
# realisation and it is selecting a prior weight for the SAME column under a
# different NOISE realisation, which is not a thing the noise should move.
const LHAT_OVERRIDE = parse(Float64, get(ARG, "lhat", "0"))
# ---- PARALLEL SINGLE-PASS MODES, 4 Dec 2026 -------------------------------
# The gate is ~240 solves of 1-7 minutes each and was 13 hours serial. Its
# parts are independent: each (lambda2, direction) sweep over the grid, and
# each edge's bisection, needs nothing from the others. So the script can be
# run as several ordinary single-process invocations writing to one shared run
# folder, with a shell driver (run_gate_sp.sh) starting them side by side:
#
#   --mode ladder                       7 unconstrained solves -> parts/ladder.jld2
#   --mode sweep --lambda2 X --dir D    one sweep              -> parts/sweep_X_D.jld2
#   --mode edges --which lower|upper    one edge, both rules   -> parts/edge_W.jld2
#   --mode assemble                     reads parts, writes the artefact, publishes
#   --mode full (default)               the old serial behaviour, unchanged
#
# --rundir names the shared run folder. No Distributed, no serialising the
# operator to workers: each process rebuilds it from stage0 (about two minutes)
# and every intermediate is a file, so a part that dies is rerun alone. Wall
# time becomes the longest sweep plus the upper edge, about 1.5 h, and the
# per-part logs say exactly which solve did what.
const MODE   = get(ARG, "mode", "full")
const RUNDIR = get(ARG, "rundir", "")
MODE in ("full", "ladder", "sweep", "edges", "assemble") ||
    error("--mode must be full, ladder, sweep, edges or assemble; got '$MODE'")
MODE == "full" || !isempty(RUNDIR) || error("--mode $MODE needs --rundir <shared run folder>")
MODE != "sweep" || (haskey(ARG, "lambda2") && haskey(ARG, "dir")) ||
    error("--mode sweep needs --lambda2 <value|lhat> and --dir fwd|bwd")
MODE != "edges" || get(ARG, "which", "") in ("lower", "upper") ||
    error("--mode edges needs --which lower|upper")
# Only `full` and `ladder` run the ML-II ladder; the others read its result.
const SKIP_LADDER = MODE in ("sweep", "edges", "assemble")

"""Rebuild the SkyTEM operator from the SEALED artefact. No truth, no column."""
function operator_from_stage0(A)
    ρ0 = fill(100.0, length(A["z"]))        # a neutral halfspace; the data, not
    ρ0[A["z"] .< 0] .= 1e12                 # the start, carries the information
    aem = SK.dBzdt(; timeslow = A["times_low"], ramplow = A["ramp_low"],
        zRxlow = A["z_rx"], zTxlow = A["z_tx"],
        timeshigh = A["times_high"], ramphigh = A["ramp_high"],
        zRxhigh = A["z_rx"], zTxhigh = A["z_tx"],
        rRx = A["r_rx"], rTx = A["r_tx"], z = copy(A["z"]), ρ = ρ0,
        lowpassfcs = A["lowpass_fc"], calcjacobian = true)
    # Install the observation. A fresh operator has ZERO-LENGTH data fields --
    # makenoisydata! is what sizes them -- so these are field ASSIGNMENTS, not
    # broadcasts, and W has to be rebuilt by hand. W is Diagonal(1/sigma) over
    # the SELECTED gates; leaving it stale would weight the new data by the old
    # noise and every chi2 downstream would be quietly wrong.
    aem.dlow = copy(A["d_low"]);        aem.dhigh = copy(A["d_high"])
    aem.σlow = copy(A["sigma_low"]);    aem.σhigh = copy(A["sigma_high"])
    aem.selectlow = copy(A["select_low"]); aem.selecthigh = copy(A["select_high"])
    aem.ndatalow = Int(A["ndata_low"]); aem.ndatahigh = Int(A["ndata_high"])
    sg = vcat(aem.σlow[aem.selectlow], aem.σhigh[aem.selecthigh])
    aem.W = sparse(Diagonal(1 ./ sg))
    aem.res = zeros(length(sg))
    aem.J = zeros(length(sg), length(aem.ρ) - 1)
    aem
end

function main()
    cfg  = SiteConfig.resolve(CFGPATH)
    info = SiteConfig.assertvalid(cfg; root = ROOT)
    d, g, pr, hy, out = cfg["data"], cfg["gate"], cfg["priors"], cfg["hypothesis"], cfg["output"]
    # Every run gets its own folder and nothing is overwritten; the flat
    # path below becomes a pointer to the newest run. Ruling of 21 Nov 2026.
    obase = isempty(OUTDIR_OVERRIDE) ? joinpath(ROOT, out["dir"]) :
            (isabspath(OUTDIR_OVERRIDE) ? OUTDIR_OVERRIDE : joinpath(ROOT, OUTDIR_OVERRIDE))
    mkpath(obase)
    odir  = if isempty(RUNDIR)
        RunOut.run_dir(obase, "stage4", cfg["name"])
    else
        rd = isabspath(RUNDIR) ? RUNDIR : joinpath(ROOT, RUNDIR); mkpath(rd); rd
    end
    parts = joinpath(odir, "parts"); mkpath(parts)   # publish_run skips directories

    @printf("Stage 4 -- gate.  site %s  (%s)%s\n", cfg["name"], cfg["label"],
            MODE == "full" ? "" : "   [mode $MODE]")
    @printf("  lineage: column %s, parent %s, role %s\n",
            d["column"], isempty(info.parent) ? "-" : info.parent, info.role)

    # INPUTS COME FROM obase, NOT odir. odir is the run folder THIS stage is
    # about to write into and it is empty when we get here; obase is the flat
    # directory where stage 0 and stage 3 published their pointers, which is
    # what the comment above says it is for. Reading from odir gave
    #
    #   ArgumentError: No file exists at given path:
    #     outputs/synth_2P/runs/stage4_synth_2P_20261203-084142/stage0_synth_2P.jld2
    #
    # five minutes into the first run of this stage through run_site.jl. It had
    # never been run through the engine: the driver has been broken since
    # 18 Nov 2026 (the Stage 2 flat-path regression), so every exercise of this
    # code since was by hand with paths supplied directly.
    A  = load(joinpath(obase, "stage0_$(cfg["name"]).jld2"))
    S3 = load(joinpath(obase, "stage3_$(cfg["name"]).jld2"))
    println("  reads: stage0 artefact + stage3 window. NO truth file is opened.")

    aem = operator_from_stage0(A)
    zall = A["zall"]; n = length(aem.ρ) - 1; ndata = A["ndata"]
    dzc = diff(vcat(0.0, collect(Float64, zall)))
    R = makeR1(n); m0 = fill(-2.0, n); RtR = Matrix(R'R)
    BETA2 = Float64(g["bayes"]["beta2"])
    Pof(l2) = (M = l2 .* RtR; M[diagind(M)] .+= l2 * BETA2; Symmetric(M))

    # ---- the window, from STAGE 3 -------------------------------------
    # The window comes from Stage 3. --top/--base override it, and exist for ONE
    # purpose: the acceptance test must force conductance over the window its
    # target numbers were established on. Stage 3's window is not stable under a
    # change upstream -- the water criterion is saturated on these columns, so the
    # window comes from a tie-break among windows the data cannot separate, and
    # the 18 Nov SNMR fix plus eight pooled ensembles moved it from 7.50-23.50 to
    # 9.25-25.25 m on 3P and 17.50-33.50 to 16.75-32.75 m on 2P. Comparing a band
    # forced over one window against targets established on another compares two
    # different problems.
    #
    # The source is RECORDED in the output and the acceptance test asserts the
    # window it got, so a production run cannot accidentally satisfy the test and
    # an accepted run cannot be mistaken for production.
    wsrc = "stage3"
    wtop = Float64(S3["fixed_window"].top); wbot = Float64(S3["fixed_window"].base)
    if haskey(ARG, "top") || haskey(ARG, "base")
        haskey(ARG, "top") && haskey(ARG, "base") ||
            error("--top and --base must be given together")
        wtop = parse(Float64, ARG["top"]); wbot = parse(Float64, ARG["base"])
        wsrc = "override"
        @printf("\n  WINDOW OVERRIDDEN: %.2f-%.2f m (Stage 3 selected %.2f-%.2f m)\n",
                wtop, wbot, Float64(S3["fixed_window"].top), Float64(S3["fixed_window"].base))
    end
    celltop = vcat(0.0, collect(Float64, zall)[1:end-1]); cellbot = collect(Float64, zall)
    ov = [max(0.0, min(cellbot[i], wbot) - max(celltop[i], wtop)) for i in 1:n]
    fixidx = findall(>(1e-9), ov)
    dzeff = copy(dzc); dzeff[fixidx] .= ov[fixidx]      # overlap-truncated
    thick = sum(dzeff[fixidx])
    @printf("\n  Stage 3 window %.2f-%.2f m (%.2f m)\n", wtop, wbot, wbot - wtop)
    @printf("  constraint acts on %d of %d cells; cells span %.2f-%.2f m\n",
            length(fixidx), n, celltop[fixidx[1]], cellbot[fixidx[end]])
    @printf("  EFFECTIVE support (overlap-truncated) = %.6f m vs window %.6f m  [gap %.2e m]\n",
            thick, wbot - wtop, abs(thick - (wbot - wtop)))
    abs(thick - (wbot - wtop)) < 1e-9 ||
        error("overlap truncation failed: forced support $thick != window $(wbot-wtop)")
    println("  forced quantity: CONDUCTANCE  sum(10^m_i * dz_eff_i) = C  [ctype=:uniform]")
    println("    every window cell HELD at log10(C/thick) and removed from the unknowns,")
    println("    so the conductance is exact by construction, not by a constraint residual")

    # ---- reference fit -----------------------------------------------
    mref, chiref = occam(aem, m0, m0, R, ndata; mode = :minimise)
    @printf("  :minimise reference fit: chi2 %.3f (/N %.3f)\n", chiref, chiref/ndata)
    flush(stdout)

    # ---- ML-II for lambda-hat ----------------------------------------
    local lhat, ladder_lhat, unimodal, mls, mlok, lamgrid
    lamgrid = Float64.(g["bayes"]["lambda2_ladder"])
    # With --lhat given, the ladder is SKIPPED, not run and discarded: the brief
    # asks tier F to reuse lambda-hat rather than re-select it, and the saving is
    # the ladder's 7 unconstrained solves per realisation.
    if LHAT_OVERRIDE > 0
        @printf("\nML-II ladder SKIPPED: lambda-hat = %.4g reused from tier P\n", LHAT_OVERRIDE)
        lhat = LHAT_OVERRIDE; ladder_lhat = NaN; unimodal = false
        mls = Float64[]; mlok = Bool[]; lamgrid = Float64[]
        @goto after_ladder
    elseif SKIP_LADDER
        lf = joinpath(parts, "ladder.jld2")
        if isfile(lf)
            Lr = load(lf)
            lhat = Lr["lhat"]; ladder_lhat = Lr["ladder_lhat"]; unimodal = Lr["unimodal"]
            mls = Lr["mls"]; mlok = Lr["mlok"]; lamgrid = Lr["lamgrid"]
            @printf("\nML-II ladder read from parts/ladder.jld2: lambda-hat = %.4g\n", lhat)
        else
            # a LAM_SET sweep or an edge does not need lambda-hat at all
            (MODE == "assemble" || (MODE == "sweep" && ARG["lambda2"] == "lhat")) &&
                error("--mode $MODE needs parts/ladder.jld2; run --mode ladder first")
            lhat = NaN; ladder_lhat = NaN; unimodal = false
            mls = Float64[]; mlok = Bool[]; lamgrid = Float64[]
            println("\nML-II ladder not needed for this part")
        end
        @goto after_ladder
    end
    println("\nML-II for lambda2")
    @printf("  %-10s %12s %10s %12s %6s  %s\n", "lambda2", "chi2", "chi2/N", "log ML", "bound", "status")
    mls = Float64[]; mlok = Bool[]
    for l2 in lamgrid
        m, chi, H, nf = occam(aem, mref, m0, R, ndata; mode = :map, lambda2 = l2,
                              beta2 = BETA2, withH = true, info = true)
        P = Pof(l2)
        ld(X) = try; 2*sum(log, diag(cholesky(Symmetric(Matrix(X))).U)); catch; logabsdet(Matrix(X))[1]; end
        v = -chi/2 - ld(H)/2 + ld(P)/2
        ok = nf.nbound == 0 && nf.settled
        push!(mls, v); push!(mlok, ok)
        @printf("  %-10.3g %12.3f %10.3f %12.2f %6d  %s\n", l2, chi, chi/ndata, v, nf.nbound,
                ok ? "usable" : "REJECTED (bound/unsettled)")
        flush(stdout)
    end
    any(mlok) || error("no usable lambda2: every ladder fit was on a bound or unsettled")
    lhat = lamgrid[findmax(i -> mlok[i] ? mls[i] : -Inf, eachindex(mls))[2]]
    jb = findmax(i -> mlok[i] ? mls[i] : -Inf, eachindex(mls))[2]
    unimodal = all(diff(mls[1:jb]) .>= 0) && all(diff(mls[jb:end]) .<= 0)
    @printf("  lambda-hat = %.4g   log ML unimodal: %s\n", lhat, unimodal ? "YES" : "NO")
    ladder_lhat = lhat
    @label after_ladder
    if MODE == "ladder"
        jldsave(joinpath(parts, "ladder.jld2"); lhat = lhat, ladder_lhat = ladder_lhat,
                unimodal = unimodal, mls = mls, mlok = mlok, lamgrid = lamgrid,
                chiref = chiref, ndata = ndata)
        println("\nwrote ", relpath(joinpath(parts, "ladder.jld2"), ROOT)); return
    end

    # ---- the conductance grid ------------------------------------------
    sb = Float64.(g["sigma_bounds"])
    # the clamp in MODEL space (log10 sigma), which is what a stored model is in
    sb_log = (log10(sb[1]), log10(sb[2]))
    # --grid overrides the config, for the launcher's smoke only: a three-node
    # single pass exercises every sweep, both edge searches and every save path
    # in a couple of minutes. Production takes the config's value.
    mode = MODE == "full" ? get(ARG, "grid", get(g, "grid_mode", "single_pass")) : "single_pass"

    function logdets(H, P, m)
        a = zeros(n); a[fixidx] .= log(10) .* (10 .^ m[fixidx]) .* dzeff[fixidx]
        Z = nullspace(reshape(a, 1, n))
        ld(X) = (Sy = Symmetric(Z' * Matrix(X) * Z);
                 try; 2*sum(log, diag(cholesky(Sy).U)); catch; logabsdet(Matrix(Sy))[1]; end)
        (ld(H), ld(P))
    end

    function sweep(l2, ltv, Cgv; laplace = true, tag = "")
        NP = length(Cgv)
        chis = fill(NaN, NP); phis = fill(NaN, NP)
        ldH = fill(NaN, NP); ldP = fill(NaN, NP)
        nb = zeros(Int, NP); good = falses(NP); cres = fill(NaN, NP)
        cap = falses(NP)       # hit NSTEPS_MAP: chi2 is an upper bound, see GATE.md
        # THE WINNING MODEL AT EACH NODE. Stage 4 stored misfits and diagnostics
        # but no model vector, so the gate-models panel could not be built from a
        # release-path output at all -- synthetic or field -- and only the
        # gate_check drivers' own `models` key made the published figure
        # possible. The model is already computed here; it was simply discarded.
        ms = [Float64[] for _ in 1:NP]
        warm = copy(mref); t0 = time()
        for (i, C) in enumerate(Cgv)
            # ctype = :uniform, NOT :cond. Ruled by the user 4 Dec 2026: keep
            # uniform, retire cond.
            #
            # fixval CHANGES MEANING WITH ctype. `:cond` takes a conductance in
            # S; `:uniform` takes a log10 CONDUCTIVITY. `ltv[i]` already holds
            # exactly that -- every caller builds its grid as
            # `Cgv = (10 .^ ltv) .* thick` -- so pass ltv[i] and never C here.
            # Passing C would hold the window at 10^C S/m and return a
            # plausible-looking misfit for a conductance nobody asked for.
            #
            # :uniform also REMOVES the window cells from the unknowns rather
            # than constraining them, so they cannot sit on a sigma bound at
            # all. That is the mechanism that broke the 4 Dec bracket: at
            # lambda2 = 0.01 the :cond solves put 15 of 15 nodes on a bound and
            # the fine grid's end node reached chi2 = 1572 where the coarse
            # pass had called the same conductivity admissible.
            v = ltv[i]
            m, chi, H, nf = occam(aem, warm, m0, R, ndata; fixidx = fixidx, fixval = v,
                                  mode = :map, ctype = :uniform, dz = dzeff, lambda2 = l2,
                                  beta2 = BETA2, withH = true, info = true)
            if nf.nbound > 0 || !nf.settled
                m2, c2, H2, nf2 = occam(aem, mref, m0, R, ndata; fixidx = fixidx, fixval = v,
                                        mode = :map, ctype = :uniform, dz = dzeff, lambda2 = l2,
                                        beta2 = BETA2, withH = true, info = true)
                nf2.phi < nf.phi && ((m, chi, H, nf) = (m2, c2, H2, nf2))
            end
            # Independent check of the forced quantity. nf.conres is occam own
            # |gcond(m) - fixval|/fixval, so it is already computed from the
            # returned model; recomputing it HERE, from the caller own dzeff
            # and fixidx, means a future change to gcond, or a dz mismatch
            # between caller and solver, cannot pass silently. 17 Nov: a driver
            # that checked neither reported a chi2 at a conductance 13x off the
            # one it named, with settled = true and a plausible-looking misfit.
            # Under :uniform there is no constraint residual to compare against
            # -- the cells are held, not constrained -- so the independent
            # recomputation IS the check, and it must be exact, not merely
            # small. It is what would catch fixval being handed a conductance
            # where a log10 conductivity belongs.
            Cach = sum(10.0^m[j] * dzeff[j] for j in fixidx)
            relc = abs(Cach - C) / C
            relc < 1e-8 || error("""
                stage 4 gate: the window is held at log10(sigma) = $v, which
                should put the window conductance at exactly $C S, but the
                returned model gives $Cach S (relative error $relc).
                Under ctype = :uniform the window cells are removed from the
                unknowns, so this cannot be a convergence effect: either fixval
                was given the wrong quantity or dzeff disagrees with the grid
                the conductances were built on. Stop.""")

            chis[i] = chi; phis[i] = nf.phi; nb[i] = nf.nbound; cres[i] = relc
            cap[i] = nf.capped
            if laplace
                ldH[i], ldP[i] = logdets(H, Pof(l2), m)
            end
            # RULED 17 Nov: admissibility is the CONSTRAINT and CONVERGENCE, not
            # bound occupancy. A cell on a stated bound is admissible; the bounds
            # are inclusive. nbound is recorded per node and never gates.
            #
            # The retired `nf.nbound == 0` term was not merely reported: it NaN'd
            # nodes out of the band and, in two-pass mode, set the bracket of the
            # fine grid. On 3P it moved the band from 0.0506-0.4320 S to
            # 0.1426-0.1795 S and put the truth at 0.2063 S outside it, while the
            # nodes it dropped sat at chi2 25.3-28.9 against a threshold of 45.84.
            # Under :uniform the forced quantity is exact by construction and
            # checked above, so the constraint term that used to stand here
            # (`nf.conres < 1e-8`) carries no information. Convergence is what
            # remains. The 17 Nov ruling above is unchanged: bound occupancy
            # still does not gate, and under :uniform the window cells cannot
            # be on a bound anyway.
            good[i] = nf.settled
            # WHY a node was excluded, to the log, per node. `good` is a single
            # bool, so a node dropped because the solver hit the 1500-forward
            # work budget or the 120-step cap is indistinguishable afterwards
            # from one the data actually reject -- and those are opposite
            # conclusions. A capped fit's chi2 is an UPPER BOUND (occam_core.jl
            # says so at `settled`), so if it still clears the threshold the
            # node is admissible, and if it does not, nothing follows: the true
            # minimum may be below it. That node is INDETERMINATE, which is what
            # src/gate_states.jl implements. Logged rather than stored because
            # adding fields here means editing best_of, revsw and both merge
            # blocks, which is not a change to make while a run is in flight.
            nf.settled || @printf("\n      node %d C=%.5g S: NOT settled -- budget=%s capped=%s nacc=%d nfev=%d chi2=%.4g\n",
                                  i, C, nf.budget, nf.capped, nf.nacc, nf.nfev, chi)
            ms[i] = copy(m)
            warm = copy(m)
            print("\r    $(tag)lambda2 $(round(l2,sigdigits=3)): $i/$NP good $(count(good))   "); flush(stdout)
        end
        println()
        @printf("    %.0f s, %d/%d admissible, %d on a bound\n",
                time()-t0, count(good), NP, count(nb .> 0))
        (chi2 = chis, phi = phis, ldH = ldH, ldP = ldP, nbound = nb, good = good,
         conres = cres, models = ms, capped = cap)
    end
    local lt, Cg, coarse_step, coarse_info
    if mode == "two_pass"
        # --npts drives BOTH passes, so the smoke can run two_pass end to end.
        # Until 20 Nov the override applied to single_pass only, every smoke
        # therefore ran single_pass, and the two_pass save path was never
        # exercised -- which is how SW[lhat] survived to kill two production runs.
        NC = NPTSC_OVERRIDE > 0 ? NPTSC_OVERRIDE :
             NPTS_OVERRIDE  > 0 ? NPTS_OVERRIDE  : Int(g["n_nodes_coarse"])
        NF = NPTS_OVERRIDE  > 0 ? NPTS_OVERRIDE  : Int(g["n_nodes_fine"])
        ltc = collect(range(log10(sb[1]), log10(sb[2]), length = NC))
        Cgc = (10 .^ ltc) .* thick
        coarse_step = ltc[2] - ltc[1]
        @printf("\nPASS 1 -- coarse, %d nodes bound to bound (sigma_eff %.3g to %.3g S/m, %.3f dex apart)\n",
                NC, sb[1], sb[2], coarse_step)
        println("  locating the REACHABLE range from bound occupancy, at lambda-hat")
        SC = sweep(lhat, ltc, Cgc; laplace = false, tag = "coarse ")
        for i in 1:NC
            @printf("    node %d  sigma_eff %-10.4g chi2 %-11.3f nbound %-3d conres %-9.2e %s\n",
                    i, 10^ltc[i], SC.chi2[i], SC.nbound[i], SC.conres[i],
                    SC.good[i] ? "REACHABLE" : "unreachable")
        end
        reach = findall(SC.good)
        length(reach) >= 2 || error("""
            the coarse pass found $(length(reach)) reachable node(s) of $NC. The fine
            grid cannot be bracketed. Either this column's conductance lies outside
            the model bounds, or the coarse grid is too sparse to land inside the
            reachable range -- raise [gate].n_nodes_coarse and re-run.""")
        lo_i, hi_i = first(reach), last(reach)
        if DEXFINE > 0
            span = ltc[hi_i] - ltc[lo_i]
            NF = max(3, round(Int, span / DEXFINE) + 1)
            @printf("\n  --dexfine %.4f over a %.4f dex reachable range -> %d fine nodes\n",
                    DEXFINE, span, NF)
        end
        lt = collect(range(ltc[lo_i], ltc[hi_i], length = NF))
        Cg = (10 .^ lt) .* thick
        coarse_info = (ltc = ltc, chi2 = SC.chi2, nbound = SC.nbound,
                       good = SC.good, reach_lo = ltc[lo_i], reach_hi = ltc[hi_i])
        @printf("\n  reachable range: sigma_eff %.4g to %.4g S/m (%.3f dex), coarse nodes %d-%d of %d\n",
                10^ltc[lo_i], 10^ltc[hi_i], ltc[hi_i]-ltc[lo_i], lo_i, hi_i, NC)
        @printf("PASS 2 -- fine, %d nodes INSIDE it, %.4f dex apart (single-pass was %.3f dex)\n",
                NF, lt[2]-lt[1], (log10(sb[2])-log10(sb[1]))/(Int(g["n_nodes"])-1))
    else
        NPTS = NPTS_OVERRIDE > 0 ? NPTS_OVERRIDE : Int(g["n_nodes"])
        lt = collect(range(log10(sb[1]), log10(sb[2]), length = NPTS))
        Cg = (10 .^ lt) .* thick
        coarse_step = NaN; coarse_info = nothing
        @printf("\n  SINGLE-PASS grid: sigma_eff %.3g to %.3g S/m (MODEL BOUNDS), %d nodes\n",
                sb[1], sb[2], NPTS)
    end
    @printf("  C from %.4g to %.4g S; inadmissible nodes are EXCLUDED, not normalised over\n",
            first(Cg), last(Cg))

    println("\nsweeping conductance")
    SW = Dict{Float64,Any}()
    # Per node, keep whichever (direction, lambda2) reached the lower ADMISSIBLE
    # chi2 -- that is what "min chi2 over the set" means, and a warm chain
    # arriving from the other side regularly finds a different local minimum.
    revsw(S) = (chi2 = reverse(S.chi2), phi = reverse(S.phi), ldH = reverse(S.ldH),
                ldP = reverse(S.ldP), nbound = reverse(S.nbound),
                good = reverse(S.good), conres = reverse(S.conres),
                models = reverse(S.models), capped = reverse(S.capped))
    # `local nn`, NOT `n`. A nested function assigning to a name that is a local
    # of the ENCLOSING function assigns to that outer local -- Julia closures
    # share the binding. Writing `n = length(A.chi2)` here silently overwrote
    # main's `n`, the cell count, with the NODE count, and the next logdets call
    # did `zeros(3)[fixidx]` and threw a BoundsError 48 minutes into the smoke.
    # Same family as the soft-scope traps already on record, and the reason the
    # smoke exists.
    function best_of(A, B)
        local nn = length(A.chi2)
        pick = [(B.good[i] && (!A.good[i] || B.chi2[i] < A.chi2[i])) for i in 1:nn]
        sel(a, b) = [pick[i] ? b[i] : a[i] for i in 1:nn]
        (chi2 = sel(A.chi2, B.chi2), phi = sel(A.phi, B.phi),
         ldH = sel(A.ldH, B.ldH), ldP = sel(A.ldP, B.ldP),
         nbound = sel(A.nbound, B.nbound), good = sel(A.good, B.good),
         conres = sel(A.conres, B.conres), models = sel(A.models, B.models),
         capped = sel(A.capped, B.capped))
    end
    n == length(aem.ρ) - 1 || error("the cell count n was clobbered: $n")
    # A sweep is about an hour. Everything solved is written after each one, so
    # a failure anywhere later costs minutes, not a day. 2P died at the very
    # last line of a five-hour run on 19 Nov and saved nothing.
    ckpt = joinpath(odir, "stage4_$(cfg["name"])_checkpoint.jld2")
    # SWEEP lambda-hat TOO, BUT KEEP IT OUT OF THE BAND.
    #
    # stage4_post.jl does `Ps[lhat]` at three sites: the headline P(TDS > X),
    # the drop-end-nodes Delta, and the median C for section 7.5. lambda-hat is
    # the right damping for an EVIDENCE calculation and the gate's own comment
    # says so -- but PASS 2 only ever swept LAM_SET, so that key never existed
    # and stage4_post died on `KeyError: key 100.0 not found`. It killed 2P
    # after five hours on 19 Nov and after thirteen on 4 Dec; the second time
    # an input-path bug was masking it, so fixing that bug revealed this one.
    # One extra fine sweep is about half an hour and it makes stages 4b, 5 and
    # 6 run at all.
    #
    # SWMIN -- and so THE BAND -- stays the minimum over LAM_SET alone, not
    # over this wider set. Including lambda-hat in the band is a change to the
    # band's definition, and on the 4 Dec evidence it would probably WIDEN it:
    # the coarse pass called sigma_eff 0.8577 S/m admissible at lambda-hat
    # while the fine pass reached chi2 = 1572 at the same conductivity at
    # lambda2 = 0.01, which is the opposite of the monotonicity LAM_SET's
    # rationale assumes. That monotonicity is a property of the ideal optimum;
    # at lambda2 = 0.01 this solver reported 15 of 15 nodes on a bound, so it
    # is failing to converge rather than finding a worse optimum. Whether the
    # band should be the minimum over a set that includes lambda-hat is a
    # decision about the gate, not a bug to be fixed in passing.
    # --rungs 1,10 : extra lambda2 values swept FOR THE PAGE's smoothest-that-fits
    # toggle and for nothing else. They join LAMS (swept, saved in `sweeps`) but
    # not LAM_SET (the band), so the band is unchanged. Without them the toggle
    # chose among {0.01, 0.1, 100} only, and at the seven 2P nodes where 100
    # did not fit it fell back to 0.1 with nothing tried in between.
    EXTRA = haskey(ARG, "rungs") ? parse.(Float64, split(ARG["rungs"], ",")) : Float64[]
    LAMS = sort(unique(vcat(LAM_SET, lhat, EXTRA)))
    @printf("\n  sweeping %d lambda2: %s\n", length(LAMS),
            join(string.(LAMS), ", "))
    @printf("  the band is the minimum over LAM_SET only: %s\n",
            join(string.(LAM_SET), ", "))
    lhat in LAM_SET ||
        @printf("  lambda-hat = %.4g is swept for stage4_post's evidence, NOT for the band\n", lhat)
    if MODE == "sweep"
        l2s = ARG["lambda2"]; dir = ARG["dir"]
        dir in ("fwd", "bwd") || error("--dir must be fwd or bwd")
        l2 = l2s == "lhat" ? lhat : parse(Float64, l2s)
        isfinite(l2) || error("lambda2 is not finite")
        S = dir == "fwd" ? sweep(l2, lt, Cg; tag = "fwd ") :
                           revsw(sweep(l2, reverse(lt), reverse(Cg); laplace = false, tag = "bwd "))
        pf = joinpath(parts, "sweep_$(l2)_$(dir).jld2")
        jldsave(pf; lambda2 = l2, dir = dir, lt = lt, Cg = Cg, chi2 = S.chi2, phi = S.phi,
                ldH = S.ldH, ldP = S.ldP, nbound = S.nbound, good = S.good, conres = S.conres,
                models = S.models, capped = S.capped)
        println("\nwrote ", relpath(pf, ROOT)); return
    end
    function loadsweep(l2, dir)
        pf = joinpath(parts, "sweep_$(l2)_$(dir).jld2")
        isfile(pf) || error("missing $(relpath(pf, ROOT)); run --mode sweep --lambda2 $l2 --dir $dir")
        F = load(pf)
        F["lt"] == lt || error("$(basename(pf)) was swept on a different grid than this process built")
        (chi2 = F["chi2"], phi = F["phi"], ldH = F["ldH"], ldP = F["ldP"], nbound = F["nbound"],
         good = F["good"], conres = F["conres"], models = F["models"], capped = F["capped"])
    end
    if MODE in ("edges", "assemble")
        for l2 in (MODE == "assemble" ? LAMS : LAM_SET)
            SW[l2] = best_of(loadsweep(l2, "fwd"), loadsweep(l2, "bwd"))
            @printf("  loaded sweep lambda2 %.4g: %d/%d admissible, %d capped\n",
                    l2, count(SW[l2].good), length(lt), count(SW[l2].capped))
        end
    else
    for l2 in LAMS
        fwd = sweep(l2, lt, Cg; tag = "fwd ")
        bwd = sweep(l2, reverse(lt), reverse(Cg); laplace = false, tag = "bwd ")
        SW[l2] = best_of(fwd, revsw(bwd))
        jldsave(ckpt; lt = lt, Cg = Cg, grid_mode = mode, lam_set = LAM_SET,
                lam_swept = LAMS,
                done = collect(keys(SW)), thick = thick, ndata = ndata,
                chiref = chiref, window = (top = wtop, base = wbot),
                sweeps = Dict(string(k) => v for (k, v) in SW))
        @printf("    checkpoint: %d of %d lambda2 written to %s\n",
                length(SW), length(LAMS), relpath(ckpt, ROOT))
    end
    end   # MODE
    SWMIN = reduce(best_of, [SW[l2] for l2 in LAM_SET])

    # ---- refine the grid near each edge ---------------------------------
    # A provisional edge is a sign change in admissibility along the solved
    # grid. Around each one, nodes are inserted at REFINEDEX spacing out to
    # REFINEHALF either side, swept at every lambda2 in both directions like
    # the rest, and merged in. The bisection that follows then starts from a
    # fine grid where it matters and a coarse one where it does not, which is
    # the whole reason the edge moved between gate_check and the release path.
    refine_added = 0; refine_nodes = Float64[]
    if REFINEDEX > 0
        gd = SWMIN.good
        cross = Float64[]
        for i in 1:(length(gd)-1)
            gd[i] != gd[i+1] && push!(cross, (lt[i] + lt[i+1]) / 2)
        end
        want = Float64[]
        for xc in cross, x in (xc - REFINEHALF):REFINEDEX:(xc + REFINEHALF)
            (x >= lt[1] - 1e-9 && x <= lt[end] + 1e-9) || continue
            any(abs(x - e) < REFINEDEX/2 for e in vcat(lt, want)) && continue
            push!(want, x)
        end
        sort!(want)
        @printf("\n  REFINEMENT: %d provisional edge(s) at %s dex; %d new nodes at %.4f dex spacing, +/- %.2f dex\n",
                length(cross), isempty(cross) ? "none" :
                join([@sprintf("%.4f", c) for c in cross], ", "), length(want), REFINEDEX, REFINEHALF)
        if !isempty(want)
            Cw = (10 .^ want) .* thick
            SWR = Dict{Float64,Any}()
            # REFINE EVERY SWEPT RUNG, not just the band's. Refinement appends
            # nodes to lt/Cg, so a rung that is not refined keeps shorter
            # arrays than the grid it is indexed against -- and stage4_post
            # indexes lambda-hat's sweep against Cg. RMIN below stays over
            # LAM_SET, so the BAND still sees only the band's rungs.
            for l2 in LAMS
                f = sweep(l2, want, Cw; tag = "refine fwd ")
                b = sweep(l2, reverse(want), reverse(Cw); laplace = false, tag = "refine bwd ")
                SWR[l2] = best_of(f, revsw(b))
            end
            RMIN = reduce(best_of, [SWR[l2] for l2 in LAM_SET])
            # merge, keeping the grid sorted in lt
            allt = vcat(lt, want); ord = sortperm(allt)
            mrg(a, b) = vcat(a, b)[ord]   # NOT `cat`: that is Base's, and shadowing it here
                                          # would reach every later call in this scope
            SWMIN = (chi2 = mrg(SWMIN.chi2, RMIN.chi2), phi = mrg(SWMIN.phi, RMIN.phi),
                     ldH = mrg(SWMIN.ldH, RMIN.ldH), ldP = mrg(SWMIN.ldP, RMIN.ldP),
                     nbound = mrg(SWMIN.nbound, RMIN.nbound), good = mrg(SWMIN.good, RMIN.good),
                     conres = mrg(SWMIN.conres, RMIN.conres), models = mrg(SWMIN.models, RMIN.models),
                     capped = mrg(SWMIN.capped, RMIN.capped))
            for l2 in LAMS
                A, B = SW[l2], SWR[l2]
                SW[l2] = (chi2 = mrg(A.chi2, B.chi2), phi = mrg(A.phi, B.phi),
                          ldH = mrg(A.ldH, B.ldH), ldP = mrg(A.ldP, B.ldP),
                          nbound = mrg(A.nbound, B.nbound), good = mrg(A.good, B.good),
                          conres = mrg(A.conres, B.conres), models = mrg(A.models, B.models),
                          capped = mrg(A.capped, B.capped))
            end
            lt = allt[ord]; Cg = (10 .^ lt) .* thick
            refine_added = length(want); refine_nodes = want
            @printf("  grid now %d nodes, %.4f to %.4f dex\n", length(lt), lt[1], lt[end])
        end
    end

    # ---- band edges by TRUE BISECTION ----------------------------------
    # Each step solves the constrained problem at a new C rather than
    # interpolating between grid nodes. That is what lets the fine grid drop to
    # 15 nodes: the grid finds the shape of the curve, the bisection finds where
    # it crosses N + delta_chi2. An edge that bisection cannot bracket inside
    # the fine grid is OPEN, and under the two-pass grid it is open by at least
    # one coarse step -- which is the error tier F exists to catch.
    l2prof = minimum(LAM_SET)      # recorded for provenance only; see LAM_SET
    target = ndata + Float64(g["band"]["delta_chi2"])
    etol = Float64(g["band"]["edge_tol"]); emax = Int(g["band"]["edge_max_iter"])
    """
    Lowest admissible chi2 at C over the WHOLE fixed set -- the band's definition.

    WARM-STARTED from `from`. EdgeFinder's contract is that `solvefn(x, from)`
    returns a lower chi2 the closer `from` is to x's own answer, and bisection is
    used instead of a grid precisely because of that continuation. Starting every
    solve from `mref` instead, as this did, discards it: at lambda2 = 0.01 a cold
    solve costs about 330 s against roughly 70 s at lambda2 = 10, so four edges
    would have run into days. Returns the winning model so the next step can
    continue from it.
    """
    function chi2_at(C, from = mref)
        best = Inf; anyok = false; bestm = from
        # :uniform takes a log10 CONDUCTIVITY, so convert the conductance the
        # bisection asked for exactly once, here. Every node grid in this file
        # satisfies Cgv = (10 .^ ltv) .* thick, so this is that same relation
        # inverted and the two cannot drift apart.
        vC = log10(C / thick)
        for l2 in LAM_SET
            mm, chi, _H, nf = occam(aem, from, m0, R, ndata; fixidx = fixidx, fixval = vC,
                                    mode = :map, ctype = :uniform, dz = dzeff, lambda2 = l2,
                                    beta2 = BETA2, withH = false, info = true)
            ok = nf.settled      # see the ruling above; :uniform forces exactly
            if ok && chi < best
                best = chi; anyok = true; bestm = mm
            end
        end
        (best, anyok, bestm)
    end
    # THE SEARCH IS THE VALIDATED MODULE, not a second implementation.
    #
    # What stood here was Stage 4's own bisection, and it carried both of the
    # bugs gate_check/edgefinder.jl was written to prevent: it moved the bracket
    # from the midpoint's status alone and never re-established it from the
    # solved set, and it had no chi2 convergence test at all -- it ran to a
    # tolerance on position or to an iteration cap. EdgeFinder re-establishes
    # the bracket every refinement, asserts it valid before computing an edge,
    # requires a node to settle against ITSELF rather than against whichever
    # node currently bounds the bracket, and is unit-tested against an injected
    # mock solver in test/test_edgefinder.jl. It is now the only search; the old
    # one is deleted rather than left selectable.
    function edge_via_module(l2, upper::Bool, thr::Float64; budget = 0)
        SWp = SWMIN            # per-node minimum over the fixed set, both directions
        # the already-solved grid, as EdgeFinder's S: abscissa -> (chi, m)
        S = Dict{Float64,Any}()
        for i in eachindex(lt)
            # SEED EACH NODE WITH ITS OWN SOLVED MODEL, not mref. The comment
            # that stood here -- "mref is the only model the sweep kept per
            # node" -- was true when written and is not now: the sweep keeps
            # every node's winning model (it is what the gate-models panel
            # draws). Seeding with mref made the FIRST probe at every new
            # abscissa a cold start from the reference model, and the edges
            # were ~8.5 of the 13 hours on 4 Dec. A probe between two grid
            # nodes now starts from the nearer node's solution, which is the
            # continuation the bisection was designed around. Falls back to
            # mref only if a node's model was not kept.
            if SWp.good[i] && isfinite(SWp.chi2[i])
                mi = (hasproperty(SWp, :models) && length(SWp.models) >= i &&
                      length(SWp.models[i]) == length(mref)) ? SWp.models[i] : mref
                S[lt[i]] = (chi = SWp.chi2[i], m = mi)   # thr applied by EdgeFinder
            end
        end
        length(S) >= 2 || return (edge = NaN, converged = false, state = "no solved nodes",
                                  nsolves = 0)
        nprobe = Ref(0); tprobe = time()
        solvefn = (x, from) -> begin
            chi, ok, mm = chi2_at(10^x * thick, from)
            nprobe[] += 1
            # FLUSHED, so the edge's log shows where the bisection is while it
            # runs. Until 4 Dec an edge wrote nothing between its setup and its
            # result, and a 1 h 42 m upper edge could not be told from a hung one.
            @printf("    probe %2d  C = %.4f S  chi2 %s  %s  +%.0f s\n", nprobe[], 10^x * thick,
                    ok ? @sprintf("%.2f", chi) : "capped/unsettled", ok ? "" : "(excluded)", time() - tprobe)
            flush(stdout)
            (chi = ok ? chi : Inf, m = mm)
        end
        # THE LOWER EDGE IS NOT AN ACCEPTANCE CRITERION, so its search is capped
        # rather than driven to convergence: on 2P it spent 37 solves extending a
        # lost bracket toward the floor. maxref 4 and max_extend 3 keep it near
        # 15 solves, and the state is reported instead of chased.
        mref_n, mext = budget > 0 ? (4, 3) : (emax, 6)
        if upper
            r = EdgeFinder.bisect_edge(S, solvefn, thr;
                                       dex_tol = etol, maxref = mref_n, max_extend = mext)
        else
            # EdgeFinder locates an UPPER crossing, so the lower edge is found by
            # reflecting the abscissa: a decreasing crossing becomes increasing.
            Sr = Dict(-k => v for (k, v) in S)
            solvefnr = (x, from) -> solvefn(-x, from)
            rr = EdgeFinder.bisect_edge(Sr, solvefnr, thr;
                                        dex_tol = etol, maxref = mref_n, max_extend = mext)
            r = (edge = isfinite(rr.edge) ? -rr.edge : NaN, converged = rr.converged,
                 state = rr.state, nsolves = rr.nsolves)
        end
        (edge = r.edge, converged = r.converged, state = r.state, nsolves = r.nsolves)
    end
    @printf("\nband edges by bisection at lambda2 = %.4g\n", l2prof)
    @printf("  absolute rule: chi2 <= N + %.2f = %.2f ; relative: chiref + %.2f = %.2f\n",
            Float64(g["band"]["delta_chi2"]), target,
            Float64(g["band"]["delta_chi2"]), chiref + Float64(g["band"]["delta_chi2"]))
    # BOTH RULES, from the same solved grid. The absolute rule (N + delta) drives
    # the verdict; the relative rule (chiref + delta) is reported beside it, as
    # agreed, so the two can be compared without a second run.
    target_rel = chiref + Float64(g["band"]["delta_chi2"])
    local rlo, rhi, rlo_rel, rhi_rel
    if MODE == "edges"
        which = ARG["which"]; up = which == "upper"
        r  = up ? edge_via_module(l2prof, true, target)     : edge_via_module(l2prof, false, target;     budget = 15)
        # --norel skips the relative-rule bisection. It is recorded for
        # comparison only -- the band uses the absolute rule -- and it doubles
        # the edge's cost, which on 2P was already more than an hour.
        rr = haskey(ARG, "norel") ? (edge = NaN, converged = false, state = "skipped (--norel)", nsolves = 0) :
             up ? edge_via_module(l2prof, true, target_rel) : edge_via_module(l2prof, false, target_rel; budget = 15)
        pf = joinpath(parts, "edge_$(which).jld2")
        jldsave(pf; which = which, edge = r.edge, converged = r.converged, state = r.state,
                nsolves = r.nsolves, rel_edge = rr.edge, rel_converged = rr.converged,
                rel_state = rr.state, rel_nsolves = rr.nsolves)
        @printf("\n  %s edge: %s  [%s]  %d solves;  relative rule: %s [%s]\n", which,
                isfinite(r.edge) ? @sprintf("%.4f S", 10^r.edge*thick) : "none", r.state, r.nsolves,
                isfinite(rr.edge) ? @sprintf("%.4f S", 10^rr.edge*thick) : "none", rr.state)
        println("wrote ", relpath(pf, ROOT)); return
    elseif MODE == "assemble"
        function loadedge(w)
            pf = joinpath(parts, "edge_$(w).jld2")
            isfile(pf) || error("missing $(relpath(pf, ROOT)); run --mode edges --which $w")
            E = load(pf)
            ((edge = E["edge"], converged = E["converged"], state = E["state"], nsolves = E["nsolves"]),
             (edge = E["rel_edge"], converged = E["rel_converged"], state = E["rel_state"], nsolves = E["rel_nsolves"]))
        end
        rlo, rlo_rel = loadedge("lower"); rhi, rhi_rel = loadedge("upper")
        println("  edges read from parts/")
    else
        rlo     = edge_via_module(l2prof, false, target;     budget = 15)
        rhi     = edge_via_module(l2prof, true,  target)
        rlo_rel = edge_via_module(l2prof, false, target_rel; budget = 15)
        rhi_rel = edge_via_module(l2prof, true,  target_rel)
    end

    """
    What SET this edge: the data, the search, or a stated limit.

      limit   the edge sits on the grid's end, which is a model bound, so the
              limit is what stopped it and not the misfit
      data    the bisection converged on a crossing
      search  it neither converged nor reached a bound within its budget
    """
    function edgestate(r, atbound)
        !isfinite(r.edge) && return "none"
        atbound && return "limit"
        r.converged ? "data" : "search"
    end
    lo_at_bound = isfinite(rlo.edge) && abs(rlo.edge - log10(sb[1])) < 2*etol
    hi_at_bound = isfinite(rhi.edge) && abs(rhi.edge - log10(sb[2])) < 2*etol
    lo_kind = edgestate(rlo, lo_at_bound)
    hi_kind = edgestate(rhi, hi_at_bound)
    elo, ehi = rlo.edge, rhi.edge
    open_lo, open_hi = !rlo.converged, !rhi.converged
    # AN EDGE THE BISECTION COULD NOT BRACKET BECAUSE THE GRID'S END NODE IS
    # ADMISSIBLE IS NOT "none" -- IT IS THE MODEL BOUND. On 2P under :uniform
    # the lowest node, sigma_eff = 0.001 S/m, fits at chi2 = 25.4, so there is
    # no crossing below it for EdgeFinder to find and it returns NaN with
    # "bracket lost, extension exhausted". That is the data saying the band
    # runs to the floor, which is exactly the case edgestate() calls `limit`
    # ("the limit is what stopped it and not the misfit"). Left as NaN it made
    # the single-pass rule below fail on isfinite(elo) -- marking a verified
    # upper edge NOT VERIFIED -- and put edge_lo_C = NaN on the page. The
    # relative-rule edges are left as they came back; the band uses these.
    if !isfinite(elo) && SWMIN.good[1] && SWMIN.chi2[1] <= target
        elo = log10(sb[1]); lo_kind = "limit"; open_lo = true
        @printf("  lower edge: no crossing above the floor (node 1 fits at chi2 %.2f) -> edge is the model bound\n",
                SWMIN.chi2[1])
    end
    if !isfinite(ehi) && SWMIN.good[end] && SWMIN.chi2[end] <= target
        ehi = log10(sb[2]); hi_kind = "limit"; open_hi = true
        @printf("  upper edge: no crossing below the ceiling (node %d fits at chi2 %.2f) -> edge is the model bound\n",
                length(lt), SWMIN.chi2[end])
    end
    nlo, nhi = rlo.nsolves, rhi.nsolves
    @printf("  lower edge sigma_eff %.5g S/m  C %.4f S  set by %s [%s]  (%d solves, capped)\n",
            isfinite(elo) ? 10^elo : NaN, isfinite(elo) ? 10^elo*thick : NaN,
            uppercase(lo_kind), rlo.state, nlo)
    @printf("  upper edge sigma_eff %.5g S/m  C %.4f S  set by %s [%s]  (%d solves)\n",
            isfinite(ehi) ? 10^ehi : NaN, isfinite(ehi) ? 10^ehi*thick : NaN,
            uppercase(hi_kind), rhi.state, nhi)

    # ---- SAVE, THEN ASSERT ---------------------------------------------
    # Ruling of 20 Nov: nothing is asserted before the artefact is on disk, and
    # an assertion that fails marks the file "unverified" rather than discarding
    # a day of solving. `verified` is written twice: false here, and the real
    # outcome immediately after the checks run.
    function writeout(verified, note)
        RunOut.save_result(joinpath(odir, "stage4_$(cfg["name"]).jld2")) do _p
        jldsave(_p;
        column = d["column"], parent = get(d,"parent",""), role = info.role,
        window = (top = wtop, base = wbot), thick = thick,
        window_source = wsrc,
        window_stage3 = (top = Float64(S3["fixed_window"].top),
                         base = Float64(S3["fixed_window"].base)),
        fixidx = fixidx, dzeff = dzeff[fixidx], lt = lt, Cg = Cg,
        lambda_hat = lhat, lamgrid = lamgrid, logML = mls, ml_usable = mlok,
        unimodal = unimodal, ndata = ndata, chiref = chiref,
        sweeps = Dict(string(k) => v for (k,v) in SW),
        # Per-node models over the whole fixed set, both directions -- the
        # per-node minimum the band is defined on. Without these a release
        # Stage 4 output cannot produce a gate-models figure.
        node_models = SWMIN.models,
        node_chi2 = SWMIN.chi2, node_good = SWMIN.good,
        # nbound RECOMPUTED from the stored model with the same predicate the
        # published tables use. The solver's own count has been seen to disagree
        # with the model beside it -- edges_3P_sed2.jld2 reads 0 at C = 0.0506 S
        # where its model has three cells on the 0.001 S/m floor -- so the count
        # that travels with the models is the one derived from them.
        node_nbound = [isempty(m) ? -1 :
                       count(x -> x <= sb_log[1] + 1e-9 || x >= sb_log[2] - 1e-9, m)
                       for m in SWMIN.models],
        node_nbound_solver = SWMIN.nbound,
        node_capped = SWMIN.capped,
        node_settled = SWMIN.good,
        m_prior = collect(info.m_prior), sigma_bounds = sb,
        grid_mode = MODE == "full" ? mode : "single_pass_parallel", coarse_step_dex = coarse_step,
        refine_dex = REFINEDEX, refine_halfwidth = REFINEHALF,
        refine_added = refine_added, refine_nodes = refine_nodes,
        edge_lo_dex = elo, edge_hi_dex = ehi, edge_lo_open = open_lo, edge_hi_open = open_hi,
        edge_lo_C = isfinite(elo) ? 10^elo*thick : NaN,
        edge_hi_C = isfinite(ehi) ? 10^ehi*thick : NaN,
        edge_lo_state = rlo.state, edge_hi_state = rhi.state,
        edge_lo_converged = rlo.converged, edge_hi_converged = rhi.converged,
        target_absolute = target, target_relative = target_rel,
        edge_lo_C_rel = isfinite(rlo_rel.edge) ? 10^rlo_rel.edge*thick : NaN,
        edge_hi_C_rel = isfinite(rhi_rel.edge) ? 10^rhi_rel.edge*thick : NaN,
        edge_lo_rel_converged = rlo_rel.converged,
        edge_hi_rel_converged = rhi_rel.converged,
        search = "gate_check/edgefinder.jl EdgeFinder.bisect_edge",
        lam_set = LAM_SET, lam_hat_unused_for_band = lhat, ctype = "uniform",
        edge_lo_kind = lo_kind, edge_hi_kind = hi_kind,
        edge_solves = nlo + nhi, edge_profile_lambda2 = l2prof,
        ladder_lambda_hat = ladder_lhat,
        coarse = coarse_info === nothing ? nothing :
                 Dict("ltc"=>coarse_info.ltc, "chi2"=>coarse_info.chi2,
                      "nbound"=>coarse_info.nbound, "good"=>coarse_info.good,
                      "reach_lo"=>coarse_info.reach_lo, "reach_hi"=>coarse_info.reach_hi),
        verified = verified, verify_note = note)
        end
        nothing
    end

    # ---- assert the fine grid's end nodes are interior -----------------
    # The fine grid was bracketed by coarse nodes already shown to be interior,
    # so its ends must be too. If they are not, the bracket is wrong and the
    # band computed inside it cannot be trusted.
    #
    # Asserted on SWMIN, the per-node minimum over the fixed lambda2 set, which
    # is the rule the band itself is defined on. It used to read SW[lhat], but
    # PASS 2 never sweeps at lambda-hat: lambda-hat drives PASS 1 only, and the
    # band uses the fixed set. SW therefore has no such key and the lookup threw
    # KeyError, killing 2P after five hours and 3P after nine. See DECISIONS.md,
    # 20 Nov.
    ok, note = true, "ok"
    if mode == "two_pass"
        ok = SWMIN.good[1] && SWMIN.good[end]
        @printf("\n  fine-grid end nodes admissible over the lambda2 set: first %s, last %s  -> %s\n",
                SWMIN.good[1] ? "yes" : "NO", SWMIN.good[end] ? "yes" : "NO",
                ok ? "ASSERTION PASSES" : "ASSERTION FAILS")
        ok || (note = "fine-grid end nodes not admissible; bracket unreliable, treat edges as OPEN")
        ok || @warn """The fine grid's end nodes are not admissible although they
            sit on coarse nodes that were. The bracket is unreliable for this column;
            treat its band edges as OPEN and widen n_nodes_coarse. The artefact is
            kept and marked unverified."""
    else
        # SINGLE PASS: there is no second grid to disagree with, so verification
        # is what the acceptance criterion actually is -- the UPPER edge was set
        # by the data, by a converged bisection, inside the model bounds. The
        # lower edge is reported but is not an acceptance criterion (see the
        # budget on its search). A node excluded only because its solve hit the
        # step cap is recorded in node_capped; its chi2 is an upper bound.
        ok = hi_kind == "data" && isfinite(elo)
        note = ok ? "ok" : "upper edge set by $(hi_kind) [$(rhi.state)], not by the data; treat as OPEN"
        ncap = count(SWMIN.capped .& .!SWMIN.good)
        @printf("\n  single-pass verification: upper edge set by %s -> %s\n",
                uppercase(hi_kind), ok ? "VERIFIED" : "NOT VERIFIED")
        ncap > 0 && @printf("  %d node(s) excluded only by the step cap (chi2 is an upper bound there)\n", ncap)
    end
    # ONE write, after the check. Until 21 Nov the artefact was written twice --
    # verified = false, then the outcome -- so that an assertion that THREW could
    # not lose the run. The assertions no longer throw: they set `ok` and `note`,
    # which is pure arithmetic on values already in memory. A single write
    # therefore loses nothing and keeps the rule that a result file is written
    # once and never over. The sweeps are on disk in the checkpoint regardless.
    writeout(ok, note)
    println("\nwrote ", relpath(joinpath(odir, "stage4_$(cfg["name"]).jld2"), ROOT),
            "  verified = ", ok, ok ? "" : "  [$note]")
    links = RunOut.publish_run(obase, odir)
    println("  run folder ", relpath(odir, ROOT), " -- ",
            length(links), " pointer(s) updated in ", relpath(obase, ROOT))
end

main()
