# Ported from udf_realdata/ into the repository. The include paths and the
# project are the only things changed from the working version: COMMON is
# fieldrun/common/ and the project is the repository root, not ../ek_prerun.
# The control file first: support modules read it at load time.
include(joinpath(@__DIR__, "..", "common", "stage_prelude.jl"))
# run_aem_transd.jl — Stage 1: trans-dimensional AEM inversion, UDF
# returning an ENSEMBLE of conductivity profiles.
#
#   julia --project=. run_aem_transd.jl --site NAME [--nsamples N] [--nchains N]
#
# This replaces the smooth Occam model as the Stage-1 product. The paper is
# explicit that Stage 1 is trans-D and that its output is an ensemble, which
# Stage 2 then draws from per SNMR sample so kernel uncertainty is propagated.
# The Occam run is still needed first, for two things only: the calibrated noise
# scale, and a sanity reference for the posterior.
#
# Modelled on synthetics/aem_HYP.jl. Two deliberate differences:
#
#  1. `make_aem_opt` is reproduced here rather than imported from
#     gadi/src/aem_setup.jl, because that file includes HiQGA's
#     electronics_halt at top level, which would define LM_times, HM_times,
#     rTx and friends in Main and collide with the UDF system in
#     udf_system.jl. Only the OptionsStat construction is wanted.
#
#  2. The resistivity bounds are set for THIS ground, not Ord-Keep's. The UDF
#     floodplain is conductive: the smooth models span 0.4 to 104 ohm.m, and
#     SMR_UD25 reaches within 0.1 dex of the Occam conductive bound. So the
#     prior runs log10 rho in [-1.0, 3.0] (0.1 to 1,000 ohm.m), which leaves
#     headroom at the conductive end where this ground actually lives and does
#     not spend prior on the 10,000 ohm.m that Ord-Keep needed and this survey
#     never sees.

using Distributed, Printf

const ARG = Dict{String,String}()
let i = 1
    while i <= length(ARGS)
        if startswith(ARGS[i], "--") && i < length(ARGS) && !startswith(ARGS[i+1], "--")
            ARG[ARGS[i][3:end]] = ARGS[i+1]; i += 2
        elseif startswith(ARGS[i], "--")
            ARG[ARGS[i][3:end]] = "true"; i += 1
        else; i += 1; end
    end
end
const SITE     = get(ARG, "site", "")
const NSAMPLES = NSAMPLES_AEM   # [mcmc] nsamples_aem, or --nsamples
const NCHAINS  = NCHAINS_CFG    # from [mcmc], or --nchains
const TMAX     = 2.5
# How many intact post-burn-in profiles go into `sigma_draws`. [aem]
# retain_draws, 0 (the default) keeping every one.
#
# This was a hardcoded 200, which discarded 90% of UD42's 2,002 assembled draws
# and 97% of UD21's 6,002. There was no reason for it. The percentile bands
# sigma10/50/90 are computed on the FULL pool above the thinning, so they were
# never affected; the cap bound only (a) the individual profiles a report page
# draws and (b) the sample behind the noise-level chi2/N quantiles, which are
# taken over the retained set alone. The three per-draw kernel consumers
# (common/udf_smr.jl, stages/run_smr_transd.jl, stages/detect_aquifer.jl) all
# index `mod1(ens, nk)`, one draw per ensemble, so only [kernel] n_draws of
# them are ever used as a kernel -- 8 of the 200, at our settings. Storage is
# not a reason either: 70 AEM cells x 8 bytes is 560 B a draw, so all 2,002
# come to 1.07 MiB against the capped 107 KiB, in a 121 KB file.
#
# Raising this does NOT make a posterior reproducible. The chain is unseeded
# (see the long note in run below), so which draws are kept reproduces and what
# they contain does not.
const NDRAWS   = Int(get(FCFG["aem"], "retain_draws", 0))
const SEED     = 20261028
# log10 resistivity prior bounds, [aem] rho_bounds_log10. The default is the UDF
# value (see the header: 0.1 to 1,000 ohm.m for a conductive floodplain); other
# ground needs its own, and Birrindudu's is more resistive.
const FBOUNDS  = permutedims(Float64.(get(FCFG["aem"], "rho_bounds_log10", [-1.0, 3.0])))

# [aem] use_ml: HiQGA's maximum-likelihood noise level. The misfit becomes
# (N/2) log chi^2 instead of chi^2/2, which integrates out an unknown overall
# scale on sigma, so the delivered noise model fixes only the RELATIVE noise
# between gates and the data set its level. This is how GA's own HiQGA run of
# the Birrindudu XCite data was made (useML = true, forceML = true), and it is
# needed there: a single sounding fits the delivered 3% + halt noise to
# chi^2/N 0.02-0.04, i.e. sigma about 5-7x too large. Off by default, which is
# what UDF ran with. The fitted level is recorded per retained draw below.
const USE_ML   = Bool(get(FCFG["aem"], "use_ml", false))

# --reassemble: skip the MCMC and rebuild aem_td_<site>.jld2 from the chain files
# already in aem_td_<site>/. For re-saving a finished run in a newer output
# format (e.g. sigma_all, added 27 Nov 2026) without paying for the sampler.
const REASSEMBLE = haskey(ARG, "reassemble")

isempty(SITE) && error("--site is required")

if !REASSEMBLE
    addprocs(NCHAINS - (nworkers() == 1 ? 0 : nworkers()))
    @assert nworkers() == NCHAINS "need $NCHAINS workers, got $(nworkers())"
end
@everywhere using Distributed, Random, HiQGA.transD_GP

include(joinpath(COMMON, "aem_lib.jl"))
using JLD2, Statistics, Random, LinearAlgebra

"""
OptionsStat for the AEM model space, in log10 resistivity.

Reproduced from gadi/src/aem_setup.jl `make_aem_opt` with only `fbounds`
changed; see the header for why it is copied rather than imported.
"""
function make_aem_opt(znall, prefix; nmin = 2, nmax = 40, fbounds = FBOUNDS)
    K = transD_GP.GP.OrstUhn()
    sdev_pos  = [0.05 * abs(diff([extrema(znall)...])[1])]
    sdev_prop = 0.07 * diff(fbounds, dims = 2)[:]
    sdev_dc   = 0.008 * diff(fbounds, dims = 2)[:]
    transD_GP.OptionsStat(
        nmin = nmin, nmax = nmax,
        xbounds = permutedims([extrema(znall)...]), fbounds = fbounds,
        fdataname = prefix, xall = permutedims(collect(znall)),
        λ = [2.0], δ = 0.1,
        sdev_prop = sdev_prop, sdev_pos = sdev_pos, sdev_dc = sdev_dc,
        save_freq = 50, demean = false, sampledc = true,
        quasimultid = false, K = K)
end

function main()
    mkpath(OUT)
    occ = joinpath(OUT, "aem_occam_$(SITE).jld2")
    isfile(occ) || error("run run_aem_occam.jl --site $SITE first (needed for the noise scale)")
    A = load(occ)
    # same operator the Occam and the gate use, at the same calibrated noise --
    # the scalar scale, or the two-term per-gate sigma (aem_lib calibrated_gates)
    g, σscale = calibrated_gates(load_gates(SITE), A)
    grid = build_grid()
    aem = build_operator(g, A["height_m"];
                         grid = grid, calcjacobian = false,
                         σ_scale = σscale, useML = USE_ML)
    ndata = length(aem.res)
    @printf("%s: %s gates (%s), ndata %d, noise %s\n", SITE, AEM_SYSTEM,
            join(["$(length(ix)) $b" for (b, ix) in data_blocks(g)], " + "), ndata,
            get(A, "noise_calibration", "inflate") == "two_term" ?
                @sprintf("two-term, convention x %.4f", A["noise_conv_factor"]) : @sprintf("x %.3f", σscale))
    @printf("  %d samples x %d chains, Tmax %.1f, log10rho bounds [%.1f, %.1f], noise level %s\n",
            NSAMPLES, NCHAINS, TMAX, FBOUNDS[1], FBOUNDS[2],
            USE_ML ? "FITTED (useML)" : "fixed"); flush(stdout)

    rundir = joinpath(OUT, "aem_td_$(SITE)"); mkpath(rundir)
    prefix = "udftd_$(SITE)_"
    prev = joinpath(OUT, "aem_td_$(SITE).jld2")
    # a reassembled file keeps the original run's record, not this config's
    prevsecs = REASSEMBLE && isfile(prev) ? load(prev, "secs") : NaN
    nsamp = REASSEMBLE && isfile(prev) ? load(prev, "nsamples") : NSAMPLES
    if REASSEMBLE
        any(f -> occursin(prefix, f), readdir(rundir)) ||
            error("--reassemble: no chain files for $SITE in $rundir")
    else
        for f in readdir(rundir)
            occursin(prefix, f) && rm(joinpath(rundir, f), force = true)
        end
    end

    opt = make_aem_opt(grid.znall, prefix)
    old = pwd(); cd(rundir)
    t0 = time()
    # THE CHAIN IS NOT SEEDED, AND CANNOT BE FROM HERE. `Random.seed!(SEED)`
    # used to live BELOW this call, where it seeds only the randperm that picks
    # which NDRAWS draws to keep -- so `seed = SEED` went into every artefact
    # describing the subsampling while the MCMC ran from whatever RNG state its
    # worker task held. Measured: two runs, one config, one seed, gave
    # sigma_draws differing by 8.05 S/m and sigma50 by 3.66, with draw_ix
    # IDENTICAL -- the tell that the seeded part reproduced and the chain did
    # not. At SMR_UD21 that spread spans a verdict boundary.
    #
    # Moving the seed here does NOT fix it, and the lines below are kept only
    # because they are correct for anything the master draws. Julia's default
    # RNG is TASK-LOCAL and Distributed runs every remotecall in a fresh task,
    # so seeding a worker in one call does not reach the sampling done in the
    # next. Measured directly:
    #
    #   seed-then-draw in separate remote calls reproduces: false
    #   seed-and-draw in the SAME remote call reproduces:   true
    #
    # HiQGA's MCMC_Driver.jl does no seeding of its own and main() takes no
    # seed argument, so the per-chain RNG is not reachable from a caller. The
    # same idiom in run_smr_transd.jl is inert for the same reason: no trans-D
    # chain in this project, AEM or SNMR, has ever been seeded, and every
    # artefact's `seed`/`seeds` field describes something other than the chain.
    # Fixing it needs HiQGA to seed inside each chain's task. Until then these
    # posteriors are one draw from a distribution of runs, not a reproducible
    # result, and nothing in the output says which draw.
    let sd = SEED   # a local: the closure must carry the VALUE to the worker,
                    # not a reference to a Main binding the worker lacks
        @sync for p in workers()
            @async remotecall_fetch(() -> (Random.seed!(sd + myid()); nothing), p)
        end
    end
    Random.seed!(SEED)
    if REASSEMBLE
        cd(old); println("  --reassemble: MCMC skipped, reading the existing chain files")
    else
        try
            transD_GP.main(opt, aem; Tmax = TMAX, nsamples = NSAMPLES,
                           nchains = NCHAINS, nchainsatone = 1)
        finally
            cd(old)
        end
        @printf("  MCMC done in %.1f min\n", (time() - t0) / 60); flush(stdout)
    end

    cd(rundir)
    opt.xall[:] .= grid.znall
    F = transD_GP.assembleTat1(opt, :fstar; temperaturenum = 1, burninfrac = 0.5)
    cd(old)
    n = length(F)
    n == 0 && error("no post-burn-in draws assembled")
    log10ρ = hcat([f[:] for f in F]...)
    σ = 10 .^ (-log10ρ)                     # S/m per AEM cell, one column per draw

    pct(p) = [quantile(view(σ, i, :), p) for i in axes(σ, 1)]
    σ10, σ50, σ90 = pct(0.10), pct(0.50), pct(0.90)
    σ05, σ95 = pct(0.05), pct(0.95)
    # A separate, deliberate stream for the subsampling, so which draws are
    # retained does not depend on how many proposals the chain happened to
    # make. This line used to be the ONLY seeding in the stage.
    Random.seed!(SEED + 1_000_000)
    ix = (NDRAWS > 0 && n > NDRAWS) ? randperm(n)[1:NDRAWS] : collect(1:n)
    NDRAWS > 0 && n > NDRAWS &&
        @printf("  thinning: keeping %d of %d assembled draws ([aem] retain_draws)\n",
                NDRAWS, n)

    # split-half drift on the unit-mean conductivity: the project's standing
    # convergence check, reported rather than gated
    h = n ÷ 2
    gm(S, k) = 10 .^ mean(log10.(S[k, :]), dims = 1) |> vec
    k60 = findall(z -> 20 <= z <= 80, grid.zall)
    d1, d2 = median(gm(σ[:, 1:h], k60)), median(gm(σ[:, h+1:2h], k60))
    @printf("  %d draws; 20-80 m geometric sigma: first half %.5f, second %.5f (drift %.2fx)\n",
            n, d1, d2, max(d1, d2) / min(d1, d2))
    @printf("  p10/p50/p90 over 20-80 m: %.5f / %.5f / %.5f S/m\n",
            10^mean(log10.(σ10[k60])), 10^mean(log10.(σ50[k60])), 10^mean(log10.(σ90[k60])))
    @printf("  Occam smooth model there: %.5f S/m\n",
            10^mean(log10.(A["sigma"][k60])))

    # The noise level the data support, per retained draw: chi^2/N at that
    # model under the noise model as given. Under useML this is the variance
    # factor HiQGA's misfit integrates over -- the same quantity GA's summary
    # plots label "Max likelihood variance adjustment" -- so sqrt of it is the
    # factor on sigma. Computed either way, so a fixed-noise run reports it too.
    mlf = [chi2(aem, log10.(σ[:, j])) / ndata for j in ix]
    @printf("  noise level: chi2/N over retained draws p10/p50/p90 %.4f / %.4f / %.4f  (sigma x %.3f at p50)\n",
            quantile(mlf, 0.1), median(mlf), quantile(mlf, 0.9), sqrt(median(mlf)))

    jldsave(joinpath(OUT, "aem_td_$(SITE).jld2");
        field_id = SITE, zall = grid.zall, zbnd = grid.zbnd,
        sigma05 = σ05, sigma10 = σ10, sigma50 = σ50, sigma90 = σ90, sigma95 = σ95,
        # every post-burn-in T = 1 draw (the viewer's density and quantiles);
        # sigma_draws is the random NDRAWS subset Stage 2 and Stage 5 use
        sigma_all = σ,
        sigma_draws = σ[:, ix], draw_ix = ix, ndraws_total = n,
        # 0 = every assembled draw kept. Recorded so an artefact says whether
        # it was thinned, which the hardcoded cap never did.
        retain_draws = NDRAWS,
        splithalf_first = d1, splithalf_second = d2,
        nsamples = nsamp, nchains = NCHAINS, Tmax = TMAX,
        noise_scale = A["noise_scale"], ndata = ndata,
        noise_calibration = get(A, "noise_calibration", "inflate"),
        fbounds = FBOUNDS, seed = SEED, secs = REASSEMBLE ? prevsecs : time() - t0,
        use_ml = USE_ML, ml_variance_factor = mlf,
        ml_variance_factor_p50 = median(mlf), ml_sigma_factor_p50 = sqrt(median(mlf)))
    println("  wrote aem_td_$(SITE).jld2 ($n draws in sigma_all, $(length(ix)) in sigma_draws)")
end

main()
