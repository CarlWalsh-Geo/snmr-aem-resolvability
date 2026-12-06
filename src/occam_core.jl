# occam_core.jl — the TESTING solver: lambda^2 is SUPPLIED by the caller.
#
# THE RULE, AND WHY THERE ARE TWO SOLVERS. Ruled 1 Dec 2026.
#
#   src/occam_core.jl             TESTING.     lambda^2 supplied. The gate walks
#                                 a fixed ladder (10, 1, 0.1, 0.01), warm-starting
#                                 each rung: the question is "does SOME model at
#                                 this forced conductance fit", so the smoothing
#                                 level is part of the question, not an outcome.
#   fieldrun/common/occam_udf.jl  ESTIMATION.  One model, lambda^2 DISCOVERED by
#                                 sweeping at every step; `trace[:l2]` reports it.
#
# The split is not a duplication to be tidied away. p_eff depends on lambda^2
# explicitly, and aem_lib.jl's `calibrate_noise_twoterm` tunes the noise
# convention factor until chi2/(ndata - p_eff) is 1 -- so p_eff is the
# DENOMINATOR OF A CALIBRATION TARGET. Supplied lambda^2 would make the
# delivered noise level follow the caller's choice of rung, and the gate's last
# rung is 0.01, which that function's own docstring identifies as the overfit
# end. occam_udf.jl's header carries the argument in full.
#
# WHAT JUSTIFIES KEEPING BOTH: test/test_two_solvers.jl. It asserts the two
# things that are true -- the full-ladder :minimise iteration is bit-identical in
# the two files, and at a FIXED lambda^2 both take the Newton step of the same
#     Phi = chi2 + lambda^2 (|R m|^2 + beta2 |m - m0|^2),
# checked against that formula built by hand from aem.J -- and it records the
# one that is not: at a fixed lambda^2 the two do NOT return the same chi2 and
# model. :map here accepts a step by Phi and so converges on Phi's minimum;
# occam_udf's :minimise accepts by chi2 and uses lambda^2 only to shape the
# step, so it stops on chi2's descent (measured 1 Dec 2026, 3P, C = 0.21 S,
# lambda^2 = 10: chi2 30.77 here against 30.00 there, Phi 78.45 against 79.02,
# |grad Phi| 2e-3 against 19). Different objectives, different minimisers,
# neither wrong. The mathematics is one thing; the files differ in who chooses
# lambda^2 AND in what a step must improve. If the bit-identity or the shared
# Newton step fails, they have drifted and one is wrong.
#
# DO NOT point the field path here to "unify" them. That was restructure stage 2
# as first written ("delete occam_udf.jl"); it is withdrawn. Bounds were the
# stated reason for the fork and are no longer a difference. lambda^2 is, and it
# is the one that changes a published number.
#
# ---------------------------------------------------------------------------
# occam_core.jl — the constrained Gauss-Newton ("constrained Occam") solver,
# shared by occam_constrained.jl (the profile) and occam_coverage.jl (the
# posterior-coverage audit). Lifted verbatim out of occam_constrained.jl so the
# two steps cannot drift apart; the constants below are its original ones and
# must not be changed casually — stored profiles were computed with them.
#
# Gauss-Newton in log10-conductivity with R1 smoothness, as HiQGA's gradientinv,
# except that (a) cells inside a depth window are held FIXED (or their MEAN is
# fixed) and only the free cells are solved for, and (b) :minimise drives chi2 as
# low as it will go rather than stopping at a target.
#
# The constraint is in the normal equations, not a clamp: with Delta_fixed = 0 the
# system restricts to H[free,free], g[free]. Smoothness across the contact is
# still penalised (R'R*m uses the FULL model), so the fit cannot buy misfit with
# an artificial jump at the boundary.
module OccamCore

using Statistics, Printf, LinearAlgebra, SparseArrays
using HiQGA.transD_GP
const SK = transD_GP.SkyTEM1DInversion

export chi2, makeR1, occam, occam_multi, setbounds!, getbounds, with_bounds,
       setcellbounds!, clearcellbounds!, getcellbounds, cellbounds_active,
       clampm!, boundkind

# The solver's clamp on log10 sigma. Held in Refs rather than as consts so the
# open-edge check can lower the floor without editing the file: the question
# "is the band's upper edge set by the data or by sigma_min?" can only be asked
# by moving sigma_min. setbounds!(-4.0, 1.0) gives sigma_min = 1e-4 S/m.
const LO_REF = Ref(-3.0)
const HI_REF = Ref(1.0)
setbounds!(lo, hi) = (LO_REF[] = lo; HI_REF[] = hi; nothing)
getbounds() = (LO_REF[], HI_REF[])

# ---- PORTED 1 Dec 2026 for gate_check. Inert unless per-cell bounds are set.
# PER-CELL bounds, for M1.2's stated plausibility limits. Empty means "use the
# scalars", so nothing changes unless limits are set. When non-empty these must
# be the same length as the model, and they are intersected with the scalars so
# a stated limit can only ever be TIGHTER than the global bound, never looser.
const LOV_REF = Ref(Float64[])
const HIV_REF = Ref(Float64[])
"""
Set per-cell bounds. `lo` and `hi` are vectors over model cells; they are
intersected with the global scalars. `clearcellbounds!()` restores scalar-only
behaviour. A cell at a per-cell bound that is TIGHTER than the global one is "at
a stated limit"; a cell at the global bound is "at a global bound", and
`boundkind` tells them apart.
"""
function setcellbounds!(lo::AbstractVector, hi::AbstractVector)
    length(lo) == length(hi) || throw(ArgumentError("per-cell bounds must match in length"))
    all(lo .<= hi) || throw(ArgumentError("per-cell lo must not exceed hi"))
    LOV_REF[] = max.(collect(Float64, lo), LO_REF[])
    HIV_REF[] = min.(collect(Float64, hi), HI_REF[])
    all(LOV_REF[] .<= HIV_REF[]) ||
        throw(ArgumentError("a stated limit lies outside the global bounds"))
    nothing
end
clearcellbounds!() = (LOV_REF[] = Float64[]; HIV_REF[] = Float64[]; nothing)
getcellbounds() = (LOV_REF[], HIV_REF[])
cellbounds_active() = !isempty(LOV_REF[])

"Clamp honouring per-cell bounds when they are set, the scalars otherwise."
function clampm!(m)
    if isempty(LOV_REF[])
        # Base.clamp!, NOT this function. A bulk rewrite of
        # `clamp!(m, LO_REF[], HI_REF[])` to `clampm!(m)` across this file hit
        # this line too and made it recurse: the gate's first solve died with
        # StackOverflowError, which the gate then recorded as REJECTED-FAR.
        # Qualified so the same edit cannot do it again.
        Base.clamp!(m, LO_REF[], HI_REF[])
    else
        lo = LOV_REF[]; hi = HIV_REF[]
        length(m) == length(lo) ||
            throw(DimensionMismatch("model has $(length(m)) cells, per-cell bounds have $(length(lo))"))
        @inbounds for i in eachindex(m); m[i] = clamp(m[i], lo[i], hi[i]); end
    end
    m
end

"""
How each cell is bounded: 0 free, 1 at a GLOBAL bound, 2 at a STATED limit that
is tighter than the global one. Reported separately because they mean different
things -- a cell at a global clamp is the solver running out of room, a cell at a
stated limit is the geology the user asserted doing the work.
"""
function boundkind(m; tol = 1e-9)
    k = zeros(Int, length(m))
    lov, hiv = LOV_REF[], HIV_REF[]
    @inbounds for i in eachindex(m)
        lo = isempty(lov) ? LO_REF[] : lov[i]
        hi = isempty(hiv) ? HI_REF[] : hiv[i]
        atlo = m[i] <= lo + tol; athi = m[i] >= hi - tol
        (atlo || athi) || continue
        glo = atlo && lo <= LO_REF[] + tol
        ghi = athi && hi >= HI_REF[] - tol
        k[i] = (glo || ghi) ? 1 : 2
    end
    k
end

"""
    with_bounds(f, lo, hi)

Run `f()` with the scalar bounds set to `lo, hi`, restoring what was set before
whatever happens.

Bounds here live in Refs, for the reason the comment above gives: the open-edge
check lowers sigma_min to ask whether an edge is set by the data or by the
floor, without editing the file. A caller that must not disturb global state
could not use this solver at all, which is why the field solver takes its
bounds as an argument. This wraps rather than replaces: a call that passes no
bounds touches none of it and is the call it always was.

try/finally, not a plain restore: the gate CATCHES solver exceptions and carries
on to the next trial value, so an exception inside `f` would otherwise leave the
floor where the caller moved it and the next solve would run against the wrong
bound in silence.

NOT REENTRANT, and neither is the Ref design it wraps -- nested or concurrent
calls share one pair of Refs. Threading the bounds through as locals is the real
fix and belongs with the rest of the solver's state.
"""
function with_bounds(f, lo, hi)
    olo, ohi = LO_REF[], HI_REF[]
    setbounds!(lo, hi)
    try
        f()
    finally
        setbounds!(olo, ohi)
    end
end
const Λ2 = 10 .^ reverse(LinRange(-2.0, 7.0, 8))
const ALPHAS = (1.0, 0.4)
const Β2 = 0.1
const NSTEPS = 25
# Levenberg damping for :map, adapted per step rather than swept. Trying every
# value on a ladder at every iteration costs one forward model per entry per
# alpha and was ~12x slower than it needed to be; the standard LM update
# (shrink mu on an accepted step, grow it on a rejected one) converges in the
# same number of steps at a fraction of the evaluations.
const MU0, MU_DOWN, MU_UP, MU_MIN, MU_MAX = 1e-2, 1/3, 3.0, 1e-10, 1e8
# RELATIVE convergence tolerance. An absolute test (phi_new < phi - 1e-9) never
# fires on phi ~ 1e4: a 1e-10 improvement still counts as progress, so the fit
# runs to the step cap long after it has converged. Measured: phi identical to
# three decimals from step 13 to step 28, at ~2 s per step.
const PHI_RTOL = 1e-9
const NSTEPS_MAP = 120
# backtracking line search along the Gauss-Newton direction: the cheap fix for
# a good direction with a bad length, which is most rejected LM steps.
const NLS_TRIES = 6
const LS_SHRINK = 0.35
# Convergence and cost control for :map. PHI_RTOL (1e-9) is the ACCEPTANCE
# threshold -- it decides whether a trial step is downhill at all. It is far too
# tight to use as a stopping rule: a step improving Phi ~ 1e3 by 1e-6 passes it,
# so without a separate test the loop always runs to the step cap making
# meaningless progress. PHI_CONV is the stopping rule, and NFEV_MAX bounds the
# work when neither test fires.
const PHI_CONV = 1e-7
const NFEV_MAX = 1500
const MU_TRIES = 8

chi2(aem, m; computeJ=false) = (SK.getresidual(aem, m; computeJ=computeJ); norm(aem.W*aem.res)^2)

function makeR1(n)
    I_, J_, V_ = Int[], Int[], Float64[]
    for i in 2:n
        push!(I_,i); push!(J_,i);   push!(V_, 1.0)
        push!(I_,i); push!(J_,i-1); push!(V_,-1.0)
    end
    sparse(I_, J_, V_, n, n)
end

"""
    occam(aem, mstart, m0, R, ndata; fixidx, fixval, mode, ctype)

`mode = :minimise` drives chi2 as low as it will go (profile likelihood).
`mode = :target`   stops at the smoothest model reaching chi2 <= ndata (Occam).
`mode = :map`      MAP under a FIXED Gaussian prior, lambda2 supplied by the
                   caller and identical at every grid point.

WHY :map EXISTS. :minimise and :target both pick lambda2 off the ladder at every
iteration, keeping whichever candidate lowers chi2 most. That makes lambda2 a
damping device, not a prior: it differs between grid points and drifts small at
convergence, where J'WJ is rank-deficient (fewer data than cells). An integrated
likelihood

    log L = -chi2/2 - 1/2 logdet(J'WJ + P),     P = lambda2*(R'R + beta2*I)

is a Laplace approximation to the integral over the free cells, and it is only
coherent if P is the SAME prior precision everywhere -- otherwise the dropped
constants 1/2 log|P| and (p/2) log 2pi do not cancel on normalisation, and the
determinant term inherits the optimiser's path rather than the data's
information. :map fixes lambda2 so that formula means what it says. lambda2 then
becomes a declared prior to be varied in the robustness sweep, not a hidden
tuning knob.
`ctype = :uniform` forces every cell in `fixidx` to `fixval` (strict: removes
shape freedom too, so its Dchi2 OVERSTATES the cost and the interval it gives is
conservative). `ctype = :mean` fixes only the window's mean log10-conductivity
and lets the shape vary — the proper profile for "this unit's conductivity".
"""
function occam(aem, mstart, m0, R, ndata; fixidx=Int[], fixval=0.0, mode=:minimise,
               ctype=:uniform, nsteps=NSTEPS, verbose=false,
               lambda2=nothing, beta2=Β2, withH=false, dz=nothing, info=false,
               chistall=0.0, chistall_n=3)
    mode === :map && (nsteps = max(nsteps, NSTEPS_MAP))
    n = length(m0)
    meanmode = (ctype === :mean) && !isempty(fixidx)
    condmode = (ctype === :cond) && !isempty(fixidx)
    if condmode
        mode === :map || throw(ArgumentError("ctype=:cond is only implemented for mode=:map"))
        dz === nothing && throw(ArgumentError("ctype=:cond needs dz, the cell thicknesses"))
        fixval > 0 || throw(ArgumentError("ctype=:cond takes fixval = conductance in S, > 0"))
    end
    free = (meanmode || condmode) ? collect(1:n) : setdiff(1:n, fixidx)
    # c is the constraint row: c'm = fixval. For :mean it averages the interval.
    c = zeros(n); meanmode && (c[fixidx] .= 1/length(fixidx))
    # ---- :cond forces CONDUCTANCE, sum 10^m_i dz_i over fixidx = fixval.
    # That is nonlinear in m, so unlike :mean it needs (a) the constraint row
    # relinearised at every iterate, a_i = ln10 * 10^m_i * dz_i, (b) the step
    # projected onto its tangent null space, and (c) the model re-projected back
    # onto the constraint surface after the step. (c) is exact and closed-form:
    # scaling every cell in the unit by a common factor multiplies the
    # conductance by that factor, so m[fixidx] .+= log10(C/g(m)) lands on the
    # surface in one shot. clamp! can knock it off again, hence the short loop.
    dzf = condmode ? Float64[dz[i] for i in fixidx] : Float64[]
    gcond(mm) = sum(10 .^ mm[fixidx] .* dzf)
    function projcond!(mm)
        for _ in 1:12
            gc = gcond(mm)
            (isfinite(gc) && gc > 0) || break
            δ = log10(fixval / gc)
            abs(δ) < 1e-13 && break
            mm[fixidx] .+= δ
            clampm!(mm)
        end
        mm
    end
    # constraint row and the linearised residual a'Δ = rc, at the current m
    function conlin(mm)
        if condmode
            a = zeros(n)
            a[fixidx] .= log(10) .* (10 .^ mm[fixidx]) .* dzf
            return a, fixval - gcond(mm)
        else
            return c, fixval - dot(c, mm)
        end
    end
    # put the start on the constraint surface
    m = copy(mstart)
    if condmode
        clampm!(m); projcond!(m)
    elseif meanmode
        m[fixidx] .+= fixval - mean(m[fixidx])        # put the start on the constraint
    elseif !isempty(fixidx)
        m[fixidx] .= fixval
    end
    clampm!(m)
    condmode && projcond!(m)
    RtR = Matrix(R'R); target = float(ndata)
    if mode === :map
        lambda2 === nothing &&
            throw(ArgumentError("mode=:map needs an explicit lambda2 -- it is the prior, not a knob"))
    end
    # In :minimise/:target the ladder IS lambda2: it is simultaneously the
    # smoothness prior and the Levenberg damping, re-chosen every step. :map
    # cannot do that -- the prior has to stay put -- so the ladder becomes a
    # damping term mu added to the diagonal of the STEP Hessian only. The prior
    # stays at lambda2, and the Hessian reported by withH excludes mu, which is
    # zero at a converged point anyway.
    ladder = Λ2
    Β2eff = float(beta2)
    l2fix = mode === :map ? float(lambda2) : NaN
    # MAP minimises the PENALISED objective, not the misfit. Using argmin(chi2)
    # here (as :minimise does) walks toward the maximum-likelihood model, and the
    # Hessian would then be evaluated somewhere that is not the MAP.
    pen(mm) = l2fix * (sum(abs2, R*mm) + Β2eff * sum(abs2, mm .- m0))
    obj(χ, mm) = mode === :map ? χ + pen(mm) : χ
    χcur = chi2(aem, m)

    if mode === :map
        # Levenberg-Marquardt on the penalised objective, fixed prior.
        #
        # THE ABORT BUG, fixed here. The previous version ran the mu ladder
        # MU_TRIES = 8 times inside one step and then did `accepted || break`,
        # abandoning the whole optimisation. Starting from MU0 = 1e-2 with
        # MU_UP = 3, that reaches mu = 21.9 at best, so any first step needing
        # heavier damping than that returned mstart UNCHANGED -- measured at
        # tag 2 and tag 2S, where chi2 came back equal to chi2(m0) to 12
        # figures and max|m - m0| was exactly zero, for every lambda2 below the
        # one node that happened to escape. ML-II then "selected" that node.
        # Two changes: the mu ladder now runs to MU_MAX within a single step
        # (one Jacobian per step, not one per ladder entry), so `accepted ||
        # break` means damping was exhausted rather than merely rationed; and a
        # backtracking line search along the Gauss-Newton direction handles the
        # common case where the direction is fine and only its length is wrong,
        # which is far cheaper than re-solving with a larger mu.
        μ = MU0
        Φcur = χcur + pen(m)
        nacc = 0; gnorm = NaN; exhausted = false; nj = 0; nfev = 0
        converged = false; budget = false
        # OFF BY DEFAULT (chistall = 0): with it zero this block cannot fire and
        # the solve is bit-for-bit what it was. With chistall > 0 the solve also
        # stops once chi2 has moved less than that over the last chistall_n
        # ACCEPTED steps -- the measured tail is 30 of 118 steps spent moving
        # chi2 by under 0.01 while PHI_CONV grinds toward 1e-7. Ported 1 Dec
        # 2026 with gate_check, which passes chistall = 0.01; no record run
        # passes it.
        stalled = false
        chihist = Float64[]
        for step in 1:nsteps
            χcur = chi2(aem, m; computeJ = true); nj += 1; nfev += 1
            Φcur = χcur + pen(m)
            JtW = aem.J' * aem.W; Wr = aem.W * aem.res
            Hb = JtW*JtW' .+ l2fix.*RtR
            g  = JtW*Wr .+ l2fix.*(RtR*m) .+ l2fix*Β2eff .* (m .- m0)
            Hb[diagind(Hb)] .+= l2fix*Β2eff
            a, rc = conlin(m)
            # projected gradient: the stationarity measure that actually applies
            # on a constrained surface (the raw gradient need not vanish there)
            if meanmode || condmode
                na = norm(a); gnorm = na > 0 ? norm(g .- (dot(a, g)/na^2).*a) : norm(g)
            else
                gnorm = norm(g[free])
            end
            accepted = false
            while true
                H = copy(Hb); H[diagind(H)] .+= μ
                local Δf
                if meanmode || condmode
                    K = [H a; a' 0.0]
                    sol = try; K \ vcat(-g, rc); catch; (K + 1e-8I) \ vcat(-g, rc); end
                    Δf = sol[1:n]
                else
                    Hff, gf = Symmetric(H[free,free]), g[free]
                    Δf = try; -(cholesky(Hff) \ gf); catch; -((Hff + 1e-8I) \ gf); end
                end
                if !any(isnan, Δf)
                    t = 1.0
                    for _ in 1:NLS_TRIES          # backtracking line search
                        mn = copy(m); mn[free] .+= t .* Δf
                        if condmode
                            clampm!(mn); projcond!(mn)
                        elseif meanmode
                            mn[fixidx] .+= fixval - mean(mn[fixidx])
                            clampm!(mn)
                        else
                            isempty(fixidx) || (mn[fixidx] .= fixval)
                            clampm!(mn)
                        end
                        χn = chi2(aem, mn); Φn = χn + pen(mn); nfev += 1
                        if Φn < Φcur - max(PHI_RTOL*abs(Φcur), 1e-12)
                            rel = (Φcur - Φn) / max(abs(Φcur), 1e-12)
                            m = mn; χcur = χn; Φcur = Φn
                            μ = max(μ*MU_DOWN, MU_MIN); accepted = true; nacc += 1
                            rel < PHI_CONV && (converged = true)
                            if chistall > 0
                                push!(chihist, χn)
                                length(chihist) > chistall_n + 1 && popfirst!(chihist)
                                if length(chihist) == chistall_n + 1 &&
                                   (maximum(chihist) - minimum(chihist)) < chistall
                                    stalled = true
                                end
                            end
                            verbose && @printf("   step %2d  chi2 %.3f  phi %.3f  mu %.2g  t %.3g  rel %.2g\n",
                                               step, χn/ndata, Φn, μ, t, rel)
                            break
                        end
                        t *= LS_SHRINK
                    end
                end
                accepted && break
                if nfev >= NFEV_MAX; budget = true; break; end
                if μ >= MU_MAX*(1 - 1e-12); exhausted = true; break; end
                μ = min(μ*MU_UP, MU_MAX)
            end
            # Stop on genuine convergence, on the work budget, or when damping
            # was exhausted without an accepted step. Only the last of those is
            # the old `accepted || break`, and it now means what it says.
            (accepted && !converged && !budget && !stalled) || break
        end
        if withH || info
            chi2(aem, m; computeJ = true)
            JtW = aem.J' * aem.W
            H = JtW*JtW' .+ l2fix.*RtR
            H[diagind(H)] .+= l2fix*Β2eff
            if info
                nlo = count(x -> x <= LO_REF[] + 1e-9, m)
                nhi = count(x -> x >= HI_REF[] - 1e-9, m)
                cres = condmode ? abs(gcond(m) - fixval)/fixval :
                       meanmode ? abs(dot(c, m) - fixval) : 0.0
                nfo = (pen = pen(m), phi = χcur + pen(m), gnorm = gnorm,
                       nbound = nlo + nhi, nlo = nlo, nhi = nhi,
                       conres = cres, nacc = nacc, njac = nj, nfev = nfev,
                       mu = μ, exhausted = exhausted, converged = converged,
                       stalled = stalled,
                       budget = budget, nsteps = nsteps, capped = (nj >= nsteps),
                       # A legitimate stop is either the relative-Phi test
                       # firing, or no descent direction being found at any mu
                       # up to MU_MAX after real progress. Running out of steps
                       # while Phi is still falling, or hitting the work budget,
                       # is not convergence -- and the chi2 such a fit reports
                       # is an upper bound, which is exactly the thing that must
                       # not be allowed to win an ML-II comparison.
                       settled = (nacc >= 1) && (converged || exhausted) &&
                                 !budget && (nj < nsteps),
                       stuck = (nacc == 0), interior = (nlo + nhi) == 0)
                return m, χcur, Symmetric(H), nfo
            end
            return m, χcur, Symmetric(H)
        end
        return m, χcur
    end

    for step in 1:nsteps
        χcur = chi2(aem, m; computeJ=true)
        JtW = aem.J' * aem.W; Wr = aem.W * aem.res
        cands = Tuple{Float64,Float64,Vector{Float64},Float64}[]   # (objective, l2/mu, model, chi2)
        for l² in ladder
            lp = mode === :map ? l2fix : l²        # prior weight
            mu = mode === :map ? l² : 0.0          # Levenberg damping, step only
            H = JtW*JtW' .+ lp.*RtR
            g = JtW*Wr .+ lp.*(RtR*m) .+ lp*Β2eff .* (m .- m0)
            H[diagind(H)] .+= lp*Β2eff + mu
            local Δf
            if meanmode
                # Equality-constrained Newton step via the KKT system
                #   [H  c] [Δ]   [-g]
                #   [c' 0] [λ] = [ 0]
                # Projecting the UNCONSTRAINED Newton step onto null(c') instead is
                # NOT the same thing and gives a badly scaled direction whenever H
                # couples the interval to its neighbours — which it does.
                K = [H c; c' 0.0]
                rhs = vcat(-g, 0.0)
                sol = try; K \ rhs; catch; (K + 1e-8I) \ rhs; end
                Δf = sol[1:n]
            else
                Hff, gf = Symmetric(H[free,free]), g[free]
                Δf = try; -(cholesky(Hff) \ gf); catch; -((Hff + 1e-8I) \ gf); end
            end
            any(isnan, Δf) && continue
            for α in ALPHAS
                mn = copy(m); mn[free] .+= α .* Δf
                if meanmode
                    mn[fixidx] .+= fixval - mean(mn[fixidx])   # clamp() can drift it
                elseif !isempty(fixidx)
                    mn[fixidx] .= fixval
                end
                clampm!(mn)
                χn = chi2(aem, mn); push!(cands, (obj(χn, mn), l², mn, χn))
            end
        end
        isempty(cands) && break
        if mode === :target
            ok = filter(c -> c[1] <= target, cands)
            best = isempty(ok) ? cands[argmin(first.(cands))] : ok[argmax([c[2] for c in ok])]
            improved = best[1] < χcur - 1e-9
            m = best[3]; χcur = best[4]
            verbose && @printf("   step %2d  chi2 %.3f\n", step, χcur/ndata)
            (χcur <= target || !improved) && break
        else
            # :minimise and :map share this branch. With a one-entry ladder the
            # argmin is over the line-search alphas only, which is what :map wants.
            best = cands[argmin(first.(cands))]
            Φcur = mode === :map ? χcur + pen(m) : χcur
            improved = best[1] < Φcur*(1 - 1e-9) - 1e-9
            !improved && break
            m = best[3]; χcur = best[4]
            verbose && @printf("   step %2d  chi2 %.3f\n", step, χcur/ndata)
        end
    end
    if withH
        # Laplace Hessian at the MAP, in the SAME parameterisation the prior is
        # written in. Recomputed from the converged model rather than reused from
        # the last trial step, which belongs to a line-search candidate.
        chi2(aem, m; computeJ=true)
        l² = float(lambda2 === nothing ? last(Λ2) : lambda2)
        JtW = aem.J' * aem.W
        H = JtW*JtW' .+ l².*RtR
        H[diagind(H)] .+= l²*Β2eff
        return m, χcur, Symmetric(H)
    end
    m, χcur
end

"Best of several starts — guards against a local minimum changing the profile."
function occam_multi(aem, starts, m0, R, ndata; kw...)
    bm = copy(first(starts)); bχ = Inf
    for s in starts
        m, χ = occam(aem, s, m0, R, ndata; kw...)
        if χ < bχ
            bm = m
            bχ = χ
        end
    end
    bm, bχ
end

end # module
