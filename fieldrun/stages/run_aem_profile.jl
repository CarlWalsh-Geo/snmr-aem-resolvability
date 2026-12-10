# Ported from udf_realdata/ into the repository. The include paths and the
# project are the only things changed from the working version: COMMON is
# fieldrun/common/ and the project is the repository root, not ../ek_prerun.
# The control file first: support modules read it at load time.
include(joinpath(@__DIR__, "..", "common", "stage_prelude.jl"))
# run_aem_profile.jl — the admissible conductivity band for each site's target
# interval, by constrained profile likelihood on the AEM data.
#
#   julia --project=. run_aem_profile.jl
#
# This is synthetics/occam_coverage.jl reduced to the part that does not need a
# sampler. For a grid of forced values of the interval's geometric-mean
# conductivity, a constrained Gauss-Newton fit finds the best misfit achievable
# with the interval held there. Where that misfit satisfies
#
#     chi2(forced) <= ndata + 3.84
#
# the data cannot reject that conductivity. The band edges are then bisected off
# the grid, because the grid steps ~0.14 dex while the misfit can jump tens of
# chi2 across one step, so a grid-read edge is located only to within a step.
# Bisection only ever moves the upper edge UP, i.e. it only ever loosens the
# certification -- the same direction as in the report.
#
# The misfit reference is ndata + 3.84, NOT the achieved minimum + 3.84. That
# fix is recorded in the project: referencing to an unconstrained smooth minimum
# that over-fits measures every Dchi2 from an over-fitted floor and excluded the
# truth on the synthetics. Both are printed; the band uses ndata.
#
# NOTHING HERE USES A POSTERIOR OR A PRIOR. That is the point of the gate: every
# objection that can be raised about the sampler lands somewhere else.

using JLD2, Printf, Statistics, DelimitedFiles, LinearAlgebra

# THREADS (julia -t N; run_task.sh passes PROFILE_THREADS). Only work that is
# INDEPENDENT runs concurrently, so the result is the serial result bit for bit:
#   * the starts of one constrained fit (best-of, chosen in start order),
#   * the upward and downward halves of the sweep, once the centre node is in,
#   * the band-edge bisections (each reads the finished profile, writes nothing).
# The polish stays a node-by-node walk, because each node starts from the one
# just polished before it. Every concurrent fit needs its own operator: a fit
# overwrites the operator's residual and Jacobian. With one thread this is the
# old serial code path.
const NT = Threads.nthreads()
NT > 1 && BLAS.set_num_threads(1)   # small solves; threads above BLAS, not inside

include(joinpath(COMMON, "aem_lib.jl"))


const NPTS   = 16
const PAD    = 20.0      # grid spans sigma_unc / PAD to sigma_unc * PAD
const NPASS  = 2
const DCHI   = [1.0, 3.84, 6.63]   # 68 / 95 / 99 % on one parameter
const RCHI   = 1.0       # stop bisecting when the bracket is worth < this chi2
const NBISECT = 14

# --wide: extend the forced grid DOWN to the model bound instead of stopping at
# sigma_unc/PAD, and classify every node three ways instead of two.
#
# WHY. The published band's lower edge is open at 19 of 19 soundings, and that
# was being read as physics. It is not: the grid runs sigma_unc/20 to
# sigma_unc*20, and at 16 of those 19 the grid floor sits 1.2 to 2.8 decades
# ABOVE the model bound of 1e-4 S/m. So "open at the floor" means the sweep
# stopped, not that the data ran out. At the other three (EK18_30, OK18_37,
# bon_mid_4) the grid floor falls BELOW the bound, so the lowest nodes could
# only be reached with cells clamped -- the defect the synthetics gate was just
# fixed for.
#
# THREE STATES, not two. A node whose model has cells on the bound has a chi2
# that is an UPPER bound on the true constrained minimum, because the optimiser
# could not go where it wanted. Calling such a node "rejected" is therefore
# unsafe in the direction that matters: it narrows the band and makes
# certification too easy. It is not admissible either. It is INDETERMINATE, and
# a band edge that abuts an indeterminate region is not a chi2 crossing.
#
# A node that PASSES with cells on the bound is admissible all the same: its
# chi2 is an upper bound on the true minimum, and that upper bound is already
# under the level. Only a node that FAILS with cells on the bound is
# indeterminate. (Carl, 10 Dec 2026; before this, every node with a bound cell
# was indeterminate, which at UD42 left a passing node outside the band.)
#
# --ceiling S/m: raise the model's conductivity ceiling (default 3.16 S/m) for
# every fit, to test whether a node that fails with cells on the ceiling still
# fails when they have room. Output goes to aem_profile_ceil<S/m>_<site>.jld2,
# so the production profile is not touched.
const WIDE = any(==("--wide"), ARGS)
const CEIL = let i = findfirst(==("--ceiling"), ARGS)
    i === nothing ? nothing : parse(Float64, ARGS[i+1])
end
const SUF  = (WIDE ? "_wide" : "") * (CEIL === nothing ? "" : @sprintf("_ceil%g", CEIL))
const BD   = CEIL === nothing ? MODEL_BOUNDS :   # [aem] rho_bounds_log10, else (-4.0, 0.5) in log10 sigma
             Bounds(MODEL_BOUNDS.lo, log10(CEIL))
const BTOL = 1e-9
nbound(m) = count(x -> x <= BD.lo + BTOL || x >= BD.hi - BTOL, m)

const FORCE = any(==("--force"), ARGS)
# --repolish: load an existing profile and keep polishing until the passes stop
# recovering misfit, then re-bisect. A profile that is still improving is an
# UPPER bound on chi2_min at the points that stalled, which overstates Dchi2,
# narrows the admissible band and therefore makes certification too EASY --
# the unsafe direction. The initial run uses NPASS passes; this drives it to
# convergence without redoing the sweep.
const REPOLISH = any(==("--repolish"), ARGS)
const MAXPASS = let i = findfirst(==("--maxpass"), ARGS)
    i === nothing ? 8 : parse(Int, ARGS[i+1])
end

function profile_site(field_id; grid = build_grid())
    # Idempotent: the profile is the expensive stage, so an existing result is
    # reused unless --force. That lets the chain be re-entered after a single
    # site is re-run without redoing the other four.
    done = joinpath(OUT, "aem_profile$(SUF)_$(field_id).jld2")
    if isfile(done) && !FORCE && !REPOLISH
        P = load(done)
        @printf("%s: profile already present (%.1f-%.1f m), skipping; --force to redo\n",
                field_id, P["win"][1], P["win"][2])
        return (field_id = field_id, win = (P["win"][1], P["win"][2]),
                σ_unc = P["sigma_unc"], lo = P["edge_lo"], hi = P["edge_hi"],
                ndata = P["ndata"], chi2n_unc = P["chi2_unc"] / P["ndata"])
    end
    A = load(joinpath(OUT, "aem_occam_$(field_id).jld2"))
    df = joinpath(OUT, "detect_$(field_id).jld2")
    isfile(df) || (println("  no detection file for $field_id, skipping"); return nothing)
    Dt = load(df)
    za, zb = Dt["win"]
    (isfinite(za) && isfinite(zb)) || (println("  $field_id has no target interval"); return nothing)

    # the scalar scale, or the two-term per-gate sigma (aem_lib calibrated_gates)
    g, scale = calibrated_gates(load_gates(field_id), A)
    aem = build_operator(g, A["height_m"];
                         grid = grid, calcjacobian = true, σ_scale = scale)
    n = length(aem.ρ) - grid.nfixed
    ndata = length(aem.res)
    zall = grid.zall
    R = makeR1(n); m0 = fill(-2.0, n)
    # one operator per thread, lent out per fit
    pool = Channel{typeof(aem)}(NT)
    put!(pool, aem); for _ in 2:NT; put!(pool, deepcopy(aem)); end
    fixidx = findall(z -> za <= z <= zb, zall)
    isempty(fixidx) && (println("  window has no AEM cells"); return nothing)

    # The stored model IS this solver's unconstrained minimum on this operator,
    # at the same noise scale, reference and regulariser, so it is refined from
    # itself rather than re-solved from cold starts: occam() exits on the first
    # step that cannot improve, which costs one Jacobian instead of a few
    # hundred forwards. The stored chi2 is checked against the re-evaluated one.
    χstored = chi2(aem, A["m_log10sigma"])
    abs(χstored - A["chi2"]) > 1e-6 * max(1.0, A["chi2"]) &&
        @printf("  NOTE: stored chi2 %.4f, re-evaluated %.4f — operator differs\n",
                A["chi2"], χstored)
    mu, χu = occam_multi(aem, [A["m_log10sigma"]], m0, R, ndata; mode = :minimise, bounds = BD)
    σ_unc = 10^mean(mu[fixidx])

    # Node spacing is preserved at the published value so a --wide profile is
    # directly comparable with the one it replaces; only the extent changes.
    const_step = 2 * log10(PAD) / (NPTS - 1)
    lt, npts = if WIDE
        # Cap the TOP at the model ceiling too. sigma_unc * PAD exceeds it at
        # the conductive sites -- UD24's published grid ran to 15.0 S/m against
        # a ceiling of 3.16 -- so those nodes were unreachable in the same way
        # the floor nodes were, and for the same reason. It never mattered at
        # UDF because every band closed well below, but a grid should not
        # contain points the parameterisation cannot represent.
        hi = min(log10(σ_unc * PAD), BD.hi)
        k  = max(NPTS, ceil(Int, (hi - BD.lo) / const_step) + 1)
        (LinRange(BD.lo, hi, k), k)
    else
        (LinRange(log10(σ_unc / PAD), log10(σ_unc * PAD), NPTS), NPTS)
    end
    targets = 10 .^ collect(lt)

    @printf("\n%s  interval %.1f-%.1f m (%d of %d AEM cells, %s)\n", field_id,
            za, zb, length(fixidx), n, Dt["win_source"])
    @printf("  ndata %d, noise %s, unconstrained chi2/N %.4f, interval sigma %.4f S/m\n",
            ndata, get(A, "noise_calibration", "inflate") == "two_term" ?
                @sprintf("two-term, convention x %.4f", A["noise_conv_factor"]) : @sprintf("x %.3f", scale),
            χu / ndata, σ_unc)
    @printf("  forced grid %.5f to %.5f S/m, %d points, step %.3f dex%s\n",
            targets[1], targets[end], npts, lt[2] - lt[1],
            WIDE ? "  [--wide: floor is the model bound]" : "")
    flush(stdout)

    χprof = fill(NaN, npts); models = Vector{Vector{Float64}}(undef, npts)
    nbd = zeros(Int, npts)
    i0 = argmin(abs.(lt .- log10(σ_unc)))
    # occam_multi with its starts run concurrently: same fits, and the winner is
    # picked by the same rule (first start in order with the lowest chi2)
    function fit1(lv, s)
        a = take!(pool)
        try
            occam(a, s, m0, R, ndata; fixidx = fixidx, fixval = lv,
                  mode = :minimise, ctype = :uniform, bounds = BD)
        finally
            put!(pool, a)
        end
    end
    function fitval(lv, starts)
        NT == 1 && return occam_multi(aem, starts, m0, R, ndata; fixidx = fixidx,
                                      fixval = lv, mode = :minimise, ctype = :uniform,
                                      bounds = BD)
        res = fetch.([Threads.@spawn fit1(lv, s) for s in starts])
        bm = copy(first(starts)); bχ = Inf
        for (m, χ) in res
            χ < bχ && (bm = m; bχ = χ)
        end
        bm, bχ
    end
    t0 = time()
    if REPOLISH && isfile(done)
        P0 = load(done)
        lt = log10.(P0["targets"]); targets = P0["targets"]
        χprof = copy(P0["chi2_prof"]); M0 = P0["models"]
        # the bound counts too, or a repolish would forget which nodes were pinned
        nbd = haskey(P0, "nbound") ? copy(P0["nbound"]) : [nbound(M0[:, i]) for i in 1:length(targets)]
        for i in 1:length(targets); models[i] = M0[:, i]; end
        @printf("  repolishing a stored profile (chi2 min %.2f), up to %d passes\n",
                minimum(filter(isfinite, χprof)), MAXPASS); flush(stdout)
    else
        # the centre node first; then the walk up and the walk down, which
        # share nothing but it, side by side
        function walk(ii)
            for i in ii
                prev = i == i0 ? mu : (i > i0 ? models[i-1] : models[i+1])
                m, χ = fitval(lt[i], [prev, mu])
                χprof[i] = χ; models[i] = m; nbd[i] = nbound(m)
            end
        end
        walk(i0:i0)
        up = Threads.@spawn walk(i0+1:npts)
        walk(i0-1:-1:1)
        wait(up)
    end
    # Convergence is judged on the points that can MOVE THE BAND, not on the
    # whole grid. The far, strongly-rejected points sit at chi2 in the
    # thousands and keep yielding large absolute improvements that are
    # irrelevant: recovering 556 chi2 at a point whose chi2 is 291,714 cannot
    # change an edge referenced to ndata + 3.84. "Relevant" is anything within
    # a factor of ten of the level.
    relevant(χv) = findall(c -> isfinite(c) && c <= 10 * (ndata + DCHI[2]), χv)
    for pass in 1:(REPOLISH ? MAXPASS : NPASS)
        gained = 0.0; gained_rel = 0.0
        rel = Set(relevant(χprof))
        ibest = argmin(χprof)
        for i in 1:npts
            starts = Vector{Vector{Float64}}([models[i]])
            i > 1 && push!(starts, models[i-1])
            i < npts && push!(starts, models[i+1])
            i != ibest && push!(starts, models[ibest])
            m, χ = fitval(lt[i], starts)
            if χ < χprof[i] - 1e-6
                d = χprof[i] - χ
                gained += d
                (i in rel) && (gained_rel += d)
                χprof[i] = χ; models[i] = m; nbd[i] = nbound(m)
            end
        end
        @printf("  polish pass %d recovered %.3f chi2 (%.3f near the level)\n",
                pass, gained, gained_rel); flush(stdout)
        gained_rel < 0.1 && break
    end
    @printf("  profile done in %.0f s\n", time() - t0); flush(stdout)

    # A constrained minimum cannot beat the unconstrained one; if it does, the
    # unconstrained run stalled and is not the reference.
    χref = min(χu, minimum(χprof))
    χref < χu - 1e-9 &&
        @printf("  NOTE: constrained sweep beat the unconstrained fit by %.3f chi2; re-referencing\n",
                χu - χref)

    rlevel = ndata + DCHI[2]
    # The relative level the synthetic gate leads with: the best achievable
    # fit plus 3.84, rather than ndata plus 3.84. Both are reported. Which one
    # a field site should lead with depends on whether its stated noise is
    # right, and chi2_ref / ndata is the number that says.
    rlevel_rel = χref + DCHI[2]
    @printf("  levels: absolute %.3f = ndata + 3.84; relative %.3f = best fit %.3f + 3.84\n",
            rlevel, rlevel_rel, χref)
    @printf("  best fit %.4f per datum, so the relative level is %s\n",
            χref / ndata, rlevel_rel < rlevel ? "TIGHTER than the absolute" : "looser")
    # THREE STATES, at a given level. A node's chi2 is an UPPER bound on the
    # true minimum when the fit put cells on the model bound. Under the level,
    # that settles it: admissible, bound or not. Over the level with cells on
    # the bound: indeterminate, since room past the bound might have let it
    # pass. Over the level with no cell on the bound: cleanly rejected.
    passes(i, L) = isfinite(χprof[i]) && χprof[i] <= L
    indet_at(i, L) = nbd[i] > 0 && !passes(i, L)
    indet = findall(i -> indet_at(i, rlevel), 1:npts)
    adm   = findall(i -> passes(i, rlevel), 1:npts)
    npin_adm = count(i -> nbd[i] > 0, adm)
    npin_adm > 0 && @printf("  %d admissible node(s) pass with cells on the model bound (counted admissible)\n", npin_adm)
    if !isempty(indet)
        @printf("  %d of %d nodes INDETERMINATE (fail, with cells on the model bound), sigma %.5g to %.5g S/m\n",
                length(indet), npts, targets[minimum(indet)], targets[maximum(indet)])
    end
    edge_lo = edge_hi = NaN; lo_open = hi_open = false
    lo_dchi = hi_dchi = NaN
    # initialised here, not in the else-branch below: if nothing is admissible
    # the branch never runs and jldsave would hit an undefined name
    lo_reason = hi_reason = "no admissible node on the grid"
    if isempty(adm)
        @printf("  NOTHING admissible at chi2 <= %.2f (min %.2f) — the interval cannot be\n",
                rlevel, minimum(χprof))
        @printf("  fixed at ANY conductivity on this grid without exceeding the level\n")
    else
        ilo, ihi = minimum(adm), maximum(adm)
        function bisect_run(i_in, i_out, level)
            lin, lout = lt[i_in], lt[i_out]
            m_in, m_out = models[i_in], models[i_out]
            χin, χout = χprof[i_in], χprof[i_out]
            for _ in 1:NBISECT
                abs(χout - χin) < RCHI && break
                lmid = (lin + lout) / 2
                m, χ = fitval(lmid, [m_in, m_out, mu])
                if χ <= level
                    lin, m_in, χin = lmid, m, χ
                else
                    lout, m_out, χout = lmid, m, χ
                end
                abs(lout - lin) < 1e-4 && break
            end
            10^lin, abs(χout - χin)
        end
        # Every bisection the absolute and relative bands will ask for, started
        # together. Each reads only the finished profile, so running them side
        # by side changes nothing. bisect() collects one, or computes it if the
        # list below missed it.
        pending = Dict{Tuple{Int,Int,Float64},Task}()
        want(i_in, i_out, level) = (haskey(pending, (i_in, i_out, level)) ||
            (pending[(i_in, i_out, level)] = Threads.@spawn bisect_run(i_in, i_out, level)))
        for level in (rlevel, rlevel_rel)
            a = findall(i -> passes(i, level), 1:npts)
            isempty(a) && continue
            l, h = minimum(a), maximum(a)
            l > 1 && !indet_at(l - 1, level) && want(l, l - 1, level)
            h < npts && !indet_at(h + 1, level) && want(h, h + 1, level)
        end
        bisect(i_in, i_out, level = rlevel) = haskey(pending, (i_in, i_out, level)) ?
            fetch(pending[(i_in, i_out, level)]) : bisect_run(i_in, i_out, level)
        # An edge is only a chi2 crossing if the node OUTSIDE it is cleanly
        # rejected. If it is indeterminate, or there is no node outside at all,
        # the edge is a limit of the sweep or of the parameterisation and must
        # be reported as open rather than bisected to a spurious precision.
        lo_reason = hi_reason = "chi2 crossing"
        if ilo == 1
            edge_lo = targets[1]; lo_open = true
            lo_reason = WIDE ? "grid floor = model bound" : "grid floor (sweep limit)"
        elseif indet_at(ilo - 1, rlevel)
            edge_lo = targets[ilo]; lo_open = true
            lo_reason = "node below is indeterminate (on the model bound)"
        else
            edge_lo, lo_dchi = bisect(ilo, ilo - 1)
        end
        if ihi == npts
            edge_hi = targets[npts]; hi_open = true
            hi_reason = "grid ceiling (sweep limit)"
        elseif indet_at(ihi + 1, rlevel)
            edge_hi = targets[ihi]; hi_open = true
            hi_reason = "node above is indeterminate (on the model bound)"
        else
            edge_hi, hi_dchi = bisect(ihi, ihi + 1)
        end
        @printf("  lower edge: %s\n  upper edge: %s\n", lo_reason, hi_reason)
        # headroom to the parameterisation, which the field table should carry
        @printf("  headroom: lower edge %.2f dex above the model floor, upper edge %.2f dex below the ceiling\n",
                log10(edge_lo) - BD.lo, BD.hi - log10(edge_hi))
        @printf("  95%% ADMISSIBLE BAND [%.5f, %.5f] S/m%s%s\n", edge_lo, edge_hi,
                lo_open ? " [OPEN low]" : "", hi_open ? " [OPEN high]" : "")
        @printf("     = [%.0f, %.0f] ohm.m, %.2f decades wide; unconstrained fit at %.4f\n",
                1 / edge_hi, 1 / edge_lo, log10(edge_hi / edge_lo), σ_unc)
    end
    # ---- the same edges under the RELATIVE level -------------------------
    edge_lo_rel = edge_hi_rel = NaN
    lo_open_rel = hi_open_rel = false
    lo_reason_rel = hi_reason_rel = "no admissible node on the grid"
    let adm_r = findall(i -> passes(i, rlevel_rel), 1:npts)
        if isempty(adm_r)
            @printf("  RELATIVE: nothing admissible at chi2 <= %.2f (min %.2f)\n",
                    rlevel_rel, minimum(χprof))
        else
            ilo_r, ihi_r = minimum(adm_r), maximum(adm_r)
            lo_reason_rel = hi_reason_rel = "chi2 crossing"
            if ilo_r == 1
                edge_lo_rel = targets[1]; lo_open_rel = true
                lo_reason_rel = WIDE ? "grid floor = model bound" : "grid floor (sweep limit)"
            elseif indet_at(ilo_r - 1, rlevel_rel)
                edge_lo_rel = targets[ilo_r]; lo_open_rel = true
                lo_reason_rel = "node below is indeterminate (on the model bound)"
            else
                edge_lo_rel, _ = bisect(ilo_r, ilo_r - 1, rlevel_rel)
            end
            if ihi_r == npts
                edge_hi_rel = targets[npts]; hi_open_rel = true
                hi_reason_rel = "grid ceiling (sweep limit)"
            elseif indet_at(ihi_r + 1, rlevel_rel)
                edge_hi_rel = targets[ihi_r]; hi_open_rel = true
                hi_reason_rel = "node above is indeterminate (on the model bound)"
            else
                edge_hi_rel, _ = bisect(ihi_r, ihi_r + 1, rlevel_rel)
            end
            @printf("  RELATIVE band [%.5f, %.5f] S/m%s%s  (%d of %d nodes)\n",
                    edge_lo_rel, edge_hi_rel, lo_open_rel ? " [OPEN low]" : "",
                    hi_open_rel ? " [OPEN high]" : "", length(adm_r), npts)
        end
    end

    for (lbl, Δ) in zip(("68%", "95%", "99%"), DCHI)
        ok = findall(i -> passes(i, ndata + Δ), 1:npts)
        isempty(ok) ? @printf("    %-4s nothing on the grid\n", lbl) :
            @printf("    %-4s [%.5f, %.5f] S/m\n", lbl, targets[minimum(ok)], targets[maximum(ok)])
    end
    flush(stdout)

    jldsave(joinpath(OUT, "aem_profile$(SUF)_$(field_id).jld2");
        field_id = field_id, win = [za, zb], win_source = Dt["win_source"],
        targets = targets, chi2_prof = χprof, chi2_ref = χref, chi2_unc = χu,
        ndata = ndata, noise_scale = scale, rlevel = rlevel, thresholds = DCHI,
        sigma_unc = σ_unc, zall = zall, fixidx = fixidx,
        models = hcat(models...), m_unconstrained = mu,
        edge_lo = edge_lo, edge_hi = edge_hi,
        edge_lo_open = lo_open, edge_hi_open = hi_open,
        edge_lo_dchi = lo_dchi, edge_hi_dchi = hi_dchi,
        npts = npts, pad = PAD, npass = NPASS,
        nbound = nbd, wide = WIDE, bound_lo = BD.lo, bound_hi = BD.hi,
        edge_lo_reason = lo_reason, edge_hi_reason = hi_reason,
        # both rules side by side; the unsuffixed names stay ABSOLUTE so
        # nothing downstream changes meaning underneath it
        window_mode = "uniform", rlevel_abs = rlevel, rlevel_rel = rlevel_rel,
        edge_lo_rel = edge_lo_rel, edge_hi_rel = edge_hi_rel,
        edge_lo_open_rel = lo_open_rel, edge_hi_open_rel = hi_open_rel,
        edge_lo_reason_rel = lo_reason_rel, edge_hi_reason_rel = hi_reason_rel)
    (field_id = field_id, win = (za, zb), σ_unc = σ_unc,
     lo = edge_lo, hi = edge_hi, ndata = ndata, chi2n_unc = χu / ndata)
end

function main()
    d = readdlm(joinpath(FieldConfig.cfgpath(FieldConfig.CFG[], "aem_sounds"), "manifest.csv"), ',', String; header = true)
    ci = Dict(strip(h) => i for (i, h) in enumerate(vec(d[2])))
    rows = []
    nattempt = 0
    for s in d[1][:, ci["field_id"]]
        (!isempty(ONLY) && s != ONLY) && continue
        nattempt += 1
        r = try profile_site(s) catch e
            @warn "profile failed for $s" exception = (e, catch_backtrace()); nothing
        end
        r !== nothing && push!(rows, r)
    end
    println("\n", "="^92)
    @printf("%-14s %-16s %9s %11s %11s %7s\n", "site", "interval m", "chi2/N",
            "sigma_lo", "sigma_hi", "decades")
    for r in rows
        @printf("%-14s %6.1f-%-9.1f %9.3f %11.5f %11.5f %7.2f\n",
                r.field_id, r.win[1], r.win[2], r.chi2n_unc, r.lo, r.hi,
                log10(r.hi / r.lo))
    end
    println("="^92)
    # A stage that produced NOTHING is a failed stage, not an empty table.
    # All three sweeps printed a bare header and exited 0 when every site was
    # skipped for missing inputs, so run_batch.sh reported "ok" for a sweep
    # that did no work at all. Say so, and say it in the exit code.
    if isempty(rows)
        @printf("\nFAILED: no site produced a result (%d attempted).\n", nattempt)
        println("A skipped site above means its input file is missing; check that")
        println("the per-site stages actually wrote their outputs.")
        exit(1)
    end
    nskip = nattempt - length(rows)
    nskip > 0 && @printf("NOTE: %d of %d sites skipped or failed.\n", nskip, nattempt)
end

main()
