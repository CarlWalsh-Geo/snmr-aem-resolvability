# occam_udf.jl — the ESTIMATION solver: one model, lambda^2 DISCOVERED.
#
# THE RULE, AND WHY THERE ARE TWO SOLVERS. Ruled 1 Dec 2026.
#
#   occam_udf.jl        ESTIMATION.  Returns ONE model and discovers lambda^2 on
#                       the way: every Gauss-Newton step sweeps the ladder and
#                       keeps the best candidate by chi2, and `trace[:l2]`
#                       reports the winner.
#   src/occam_core.jl   TESTING.     lambda^2 is SUPPLIED. The gate walks a fixed
#                       ladder (10, 1, 0.1, 0.01) warm-started, because the
#                       question there is "does SOME model at this forced
#                       conductance fit", so the smoothing level is part of the
#                       question rather than an outcome.
#
# WHY A DISCOVERED lambda^2 IS LOAD-BEARING. p_eff, the effective number of
# parameters, is
#
#     tr( Jw (Jw'Jw + lambda^2 (R'R + beta2 I))^-1 Jw' )
#
# so it depends on lambda^2 explicitly, and aem_lib.jl's
# `calibrate_noise_twoterm` iterates the noise convention factor until
# chi2/(ndata - p_eff) is 1. p_eff is therefore the DENOMINATOR OF A CALIBRATION
# TARGET, not a diagnostic: it sets the number every later misfit is measured
# against. Solved with lambda^2 supplied, p_eff would follow from the caller's
# choice of rung rather than from the data. And the gate's last rung is 0.01,
# which `calibrate_noise_twoterm`'s own docstring calls the overfit end -- the
# synthetics' 0.01 models pin 3-28 of 65 cells on the bounds where the smoothest
# fitting models pin none, and "a noise level calibrated to a bound-pinned model
# is calibrated to an overfit".
#
# WHAT JUSTIFIES KEEPING BOTH: test/test_two_solvers.jl. It asserts what is
# true -- the full-ladder :minimise iteration here is bit-identical to
# occam_core's (chi2 and model to the last bit at C = 0.21 and 0.30 S), and at a
# FIXED lambda^2 both solvers take the Newton step of the same
#     Phi = chi2 + lambda^2 (|R m|^2 + beta2 |m - m0|^2),
# checked against that formula built by hand -- and records what is not: at a
# fixed lambda^2 the two do NOT return the same chi2 and model, and the day this
# header claimed they must produced three invalidated measurements before anyone
# ran it. The reason is the acceptance rule. occam_core's :map accepts a step by
# Phi and converges on Phi's minimum (|grad Phi| ~ 1e-3 there); :minimise here
# accepts by chi2, so lambda^2 shapes the step direction and the iteration stops
# on chi2's descent, at a point with LOWER chi2 and HIGHER Phi (|grad Phi| ~ 10).
# Measured 1 Dec 2026, 3P, C = 0.21, lambda^2 = 10: chi2 30.00 here against
# 30.77 there, Phi 79.02 against 78.45, max |dm| 0.27. Different objectives,
# different minimisers, neither wrong. `lambda2` below exists to make the test
# writable: Λ2 is a module constant, so without it the sweep cannot be pinned.
#
# ---------------------------------------------------------------------------
# MEASURED 1 Dec 2026, AND LEFT UNCHANGED ON PURPOSE. Open for examination.
#
# On the synthetic 3P problem (window 7.5-23.5 m, ndata 42, bounds 1e-3 to
# 2.0 S/m), `mode = :minimise` here against occam_core down its warm-started
# ladder:
#
#     C (S)    occam_core    occam_udf    diff
#     0.016      25.22142     26.59412    1.37
#     0.21       25.35288     28.07655    2.72     <- the true conductance
#     0.30       28.81058     32.29475    3.48     <- the paper's test-one edge
#     0.36       43.23391     68.74921   25.5
#     1.0     12854.43989  16107.83963    3253
#
# The ladder is lower at EVERY point. Under each column's own relative rule
# (chi2ref + 3.84) that flips a verdict at C = 0.30: the ladder allows it
# (28.811 against a threshold of 29.061), this sweep rejects it (32.295 against
# 30.434). The paper's 0.30 S comes from the gate, i.e. from the ladder, so the
# published number is the stronger one.
#
# THE COLUMNS ARE NOT "core versus udf". The left column is the GATE'S
# procedure -- occam_core in mode = :map, warm-started down 10, 1, 0.1, 0.01 --
# and the right is the :minimise sweep. occam_core's own :minimise gives the
# right-hand column bit for bit (test_two_solvers.jl), so the gap is between two
# PROCEDURES, not two files: a warm-started Phi-minimisation down a ladder beats
# a chi2-accepting sweep with a two-deep line search.
#
# IT IS NOT THE STEP BUDGET. With nsteps = 400 instead of the default 25 the
# numbers above are identical to five decimals: 0% of the gap closes. The loop
# exits on its own rule after 11 steps at C = 0.21 and 6 at C = 0.30, so the
# extra budget is never used.
#
# IT IS THE STOPPING RULE AND THE LINE SEARCH. `!improved && break` fires the
# first time no candidate beats chi2 by 1e-6 relative, and ALPHAS is only
# (1.0, 0.4), so a step that overshoots has nowhere smaller to go: "no candidate
# improved" can mean "the full step and 40% of it both overshoot" rather than
# "converged". occam_core can shrink to 0.35, 0.122, 0.043, 0.015, 0.005 and its
# trust region reduces damping instead of giving up. The trajectory at C = 0.30
# is chi2/N 3.484 -> 1.068 -> 0.770 -> 0.769, break: it passes chi2/N = 1 in one
# step and then stalls.
#
# THE STALL IS MEASURED, not inferred. From this sweep's stopping point a
# Newton step at the SAME rung with a finer alpha still lowers chi2: at
# C = 0.21, alpha = 0.2 on the 0.19 rung gains 0.55 chi2; at C = 0.30,
# alpha = 0.1 gains 0.61. On the 1e7 to 3.7 rungs no alpha down to 0.005
# helps, so it is the small-lambda^2 end that overshoots, which is where
# the fit is being decided.
#
# WHY THIS IS LEFT ALONE. For ESTIMATION this behaviour is right, and that is
# this file's job: Occam inversion stops at a target and prefers the smoothest
# model that reaches it, and driving chi2 to the floor is overfitting --
# `mode = :target` does exactly that, stopping at the smoothest model reaching
# chi2 <= ndata. The stall above is in `:minimise`, which this file's own
# docstring labels "profile likelihood" -- a TESTING job. Its one caller is
# stages/run_aem_profile.jl, which asks for :minimise at both call sites.
#
# So the narrow claim, and the only one supported: a field REJECTION rests on
# :minimise finding the minimum, and :minimise here stops short. By the gate's
# own logic an allowed value is certain (a fitting model was found) while a
# rejection is only as good as the search, so the field bands may be NARROWER
# than the data warrant.
#
# MEASURED ON UD42, 1 Dec 2026, and it moves the published edge -- the other
# way. The stored SMR_UD42 profile (ud42_uw, window 26.5-43.8 m, ndata 41,
# level 44.84, 16 nodes, two polish passes) was re-polished from its own
# stored models with ALPHAS deepened to (1, .4, .2, .1, .05, .02, .01), in an
# in-memory copy of this module; nothing on disk changed. The stored chi2 were
# reproduced to 0.0 first. Under the shallow ladder a further polish pass
# recovers 0.02 chi2, so the stored profile is converged under its own rule.
# Under the deep ladder:
#
#     node   sigma S/m   stored chi2 -> deep    status (stage rule)
#      12     0.064        15.95 -> 15.17       admissible -> INDETERMINATE
#      13     0.095        18.73 -> 16.60       admissible -> INDETERMINATE
#      14     0.142        32.03 -> 27.12       indeterminate, unchanged
#      16     0.315       669.41 -> 482.04      rejected -> INDETERMINATE
#     unconstrained         15.03 -> 13.69
#
# No node crosses the 44.84 level in either direction: the chi2 gains are 0.8
# to 5 near the level, and 187 at the far node that was never in doubt. What
# changes status is the BOUND RULE. In every deep fit the better model puts
# cell 38 (101.5 m, far below the window) on the 3.16 S/m ceiling, where the
# shallow fit had left it at 2.6, 2.2 and 1.9 S/m -- the search stalled just
# short of the ceiling, and the deeper alpha finishes the job. The stage calls
# a bound-pinned node indeterminate, and sets the upper edge at the last
# admissible node below one, so the published upper edge would move from
# 0.095 S/m (node 13) to 0.043 S/m (node 11): 0.35 dex, by the indeterminacy
# rule and not by the data. That is the opposite of the "narrower than the data
# warrant" worry above, and it says the stall was protecting the band from a
# different defect: a deep conductor the ceiling cannot hold.
#
# So deepening ALPHAS is NOT a free improvement, and it is not done here. The
# stall and the ceiling interact, and the right fix is to the bound rule or the
# ceiling (a 3.16 S/m cap at 100 m under UD42 is a modelling choice the data
# are arguing with), measured on more than one site, before the line search is
# touched. Nothing in this file is tuned in the meantime.
#
# THE EARLIER STATED REASON FOR THE FORK IS OBSOLETE, recorded because it
# explains the file. It read: occam_core hard-codes LO, HI = -3.0, 1.0, which
# would clip East Kimberley profiles reaching ~2700 ohm.m, so bounds were made
# arguments here. occam_core now has setbounds! and with_bounds, so bounds no
# longer separate them. It also claimed "everything else is unchanged,
# deliberately", which has not been true for some time: occam_core has since
# gained a Levenberg-Marquardt trust region, a line search, mode = :map,
# ctype = :cond and the chistall rule.
#
# Model vector is log10 CONDUCTIVITY, as in synthetics/aem_occam.jl.
module OccamUDF

using Statistics, Printf, LinearAlgebra, SparseArrays
using HiQGA.transD_GP
# getresidual is HiQGA's GENERIC function (declared in AbstractOperator.jl and
# extended by each system module), so this works for any HiQGA 1D AEM operator:
# SkyTEM1DInversion.dBzdt (UDF) and VTEM1DInversion.dBzdt (XCite) alike. It was
# called as SkyTEM1DInversion.getresidual, which is the same function object --
# spelled here by its generic name so the system-independence is visible.
const getresidual = transD_GP.getresidual

export chi2, makeR1, occam, occam_multi, Bounds

const Λ2 = 10 .^ reverse(LinRange(-2.0, 7.0, 8))
const ALPHAS = (1.0, 0.4)
const Β2 = 0.1
const NSTEPS = 25

"Model bounds in log10 conductivity. Default spans 10,000 to 0.3 ohm.m."
struct Bounds
    lo::Float64
    hi::Float64
end
Bounds() = Bounds(-4.0, 0.5)

chi2(aem, m; computeJ = false) =
    (getresidual(aem, m; computeJ = computeJ); norm(aem.W * aem.res)^2)

function makeR1(n)
    I_, J_, V_ = Int[], Int[], Float64[]
    for i in 2:n
        push!(I_, i); push!(J_, i);     push!(V_, 1.0)
        push!(I_, i); push!(J_, i - 1); push!(V_, -1.0)
    end
    sparse(I_, J_, V_, n, n)
end

"""
    occam(aem, mstart, m0, R, ndata; fixidx, fixval, mode, ctype, bounds)

`mode = :minimise` drives chi2 as low as it will go (profile likelihood).
`mode = :target`   stops at the smoothest model reaching chi2 <= ndata.
`ctype = :mean`    fixes only the window's MEAN log10 conductivity, letting the
                   shape vary -- the proper profile for "this unit's conductivity".
`ctype = :uniform` forces every cell in `fixidx` to `fixval` (conservative).
"""
function occam(aem, mstart, m0, R, ndata; fixidx = Int[], fixval = 0.0,
               mode = :minimise, ctype = :uniform, nsteps = NSTEPS,
               bounds::Bounds = Bounds(), verbose = false, trace = nothing,
               lambda2 = nothing)
    LO, HI = bounds.lo, bounds.hi
    n = length(m0)
    meanmode = (ctype === :mean) && !isempty(fixidx)
    free = meanmode ? collect(1:n) : setdiff(1:n, fixidx)
    c = zeros(n); meanmode && (c[fixidx] .= 1 / length(fixidx))
    m = copy(mstart)
    if meanmode
        m[fixidx] .+= fixval - mean(m[fixidx])
    elseif !isempty(fixidx)
        m[fixidx] .= fixval
    end
    clamp!(m, LO, HI)
    RtR = Matrix(R'R); target = float(ndata)
    χcur = chi2(aem, m)
    for step in 1:nsteps
        χcur = chi2(aem, m; computeJ = true)
        JtW = aem.J' * aem.W; Wr = aem.W * aem.res
        cands = Tuple{Float64,Float64,Vector{Float64}}[]
        # `lambda2` PINS THE SWEEP TO ONE VALUE, and exists only so the two
        # solvers can be compared on equal terms (test/test_two_solvers.jl):
        # Λ2 is a module constant, so without this the sweep cannot be fixed
        # and any comparison is this solver's search against the other's
        # supplied rung, which is a different question. Default `nothing`
        # sweeps the full ladder, so every existing caller is unchanged --
        # byte for byte the same iteration it always did.
        for l² in (lambda2 === nothing ? Λ2 : (float(lambda2),))
            H = JtW * JtW' .+ l² .* RtR
            g = JtW * Wr .+ l² .* (RtR * m) .+ l² * Β2 .* (m .- m0)
            H[diagind(H)] .+= l² * Β2
            local Δf
            if meanmode
                K = [H c; c' 0.0]
                rhs = vcat(-g, 0.0)
                sol = try; K \ rhs; catch; (K + 1e-8I) \ rhs; end
                Δf = sol[1:n]
            else
                Hff, gf = Symmetric(H[free, free]), g[free]
                Δf = try; -(cholesky(Hff) \ gf); catch; -((Hff + 1e-8I) \ gf); end
            end
            any(isnan, Δf) && continue
            for α in ALPHAS
                mn = copy(m); mn[free] .+= α .* Δf
                if meanmode
                    mn[fixidx] .+= fixval - mean(mn[fixidx])
                elseif !isempty(fixidx)
                    mn[fixidx] .= fixval
                end
                clamp!(mn, LO, HI)
                push!(cands, (chi2(aem, mn), l², mn))
            end
        end
        isempty(cands) && break
        if mode === :target
            ok = filter(c -> c[1] <= target, cands)
            best = isempty(ok) ? cands[argmin(first.(cands))] :
                                 ok[argmax([c[2] for c in ok])]
            improved = best[1] < χcur - 1e-9
            m = best[3]; χcur = best[1]
            trace === nothing || (trace[:l2] = best[2])
            verbose && @printf("   step %2d  chi2/N %.3f\n", step, χcur / ndata)
            (χcur <= target || !improved) && break
        else
            best = cands[argmin(first.(cands))]
            improved = best[1] < χcur * (1 - 1e-6) - 1e-9
            !improved && break
            m = best[3]; χcur = best[1]
            trace === nothing || (trace[:l2] = best[2])
            verbose && @printf("   step %2d  chi2/N %.3f\n", step, χcur / ndata)
        end
    end
    m, χcur
end

"""
Best of several starts — guards against a local minimum changing the profile.

`trace`, if a Dict, receives `:l2`, the lambda^2 of the last step the WINNING
start accepted (absent if it accepted none) -- the regularisation the returned
model was actually solved at, which run_aem_occam.jl's noise calibration needs.
"""
function occam_multi(aem, starts, m0, R, ndata; trace = nothing, kw...)
    bm = copy(first(starts)); bχ = Inf; bt = Dict{Symbol,Any}()
    for s in starts
        t = Dict{Symbol,Any}()
        m, χ = occam(aem, s, m0, R, ndata; trace = t, kw...)
        if χ < bχ
            bm = m; bχ = χ; bt = t
        end
    end
    trace === nothing || merge!(trace, bt)
    bm, bχ
end

end # module
