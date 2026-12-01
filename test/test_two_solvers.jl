# test_two_solvers.jl -- what the two solvers share, and what they do not.
#
# src/occam_core.jl (testing, lambda^2 supplied) and fieldrun/common/occam_udf.jl
# (estimation, lambda^2 discovered) are kept apart deliberately; both headers
# give the argument. The claim the split rests on is that the MATHEMATICS is one
# thing and the files differ only in who chooses lambda^2. This checks that
# claim in the form in which it is true, and records the form in which it is
# not, because the second form was asserted in both headers for a day and
# produced three invalidated measurements before anyone ran it.
#
# WHAT IS TRUE, and asserted here (measured 1 Dec 2026, synthetic 3P, window
# 7.5-23.5 m, ndata 42, bounds 1e-3 to 2.0 S/m):
#
#   1. SAME ALGORITHM. With the full ladder, `mode = :minimise` in the two files
#      is the same iteration: chi2 and model agree to the last bit at C = 0.21
#      and 0.30 S (relative difference 0.00e+00, max |dm| 0.00e+00). The 1e-9
#      (core) against 1e-6 (udf) relative improvement tolerance did not fire.
#   2. SAME NEWTON SYSTEM. At a FIXED lambda^2 and from an identical model, each
#      solver's step is the step of
#          Phi = chi2 + lambda^2 (|R m|^2 + beta2 |m - m0|^2),   beta2 = 0.1
#      built here by hand from aem.J: udf's one-step model is m + alpha*Delta
#      with alpha exactly 1.0 or 0.4 (spread across cells 5e-15), and core's
#      first accepted :map step reproduces the hand-predicted chi2 and Phi at
#      mu = MU0, t = 1 to every printed digit. Same gradient, same Hessian.
#   3. core :map CONVERGES ON Phi: at its returned model the hand-built gradient
#      of Phi over the free interior cells is 2e-3 to 1.5e-2 (lambda^2 = 10, 1),
#      against 5 to 24 at udf's returned model.
#
# WHAT IS FALSE, and recorded rather than asserted: "at a fixed lambda^2 both
# return the same chi2 and the same model". They do not, and neither is wrong.
# core :map ACCEPTS A STEP BY Phi and so minimises the penalised objective; udf
# :minimise ACCEPTS BY chi2 and uses lambda^2 only to shape the step direction,
# so it minimises the misfit along Phi-Newton directions and stops where the
# next Phi-step would raise chi2. Those are different objectives with different
# minimisers. Measured at C = 0.21, lambda^2 = 10: chi2 30.774 (core) against
# 30.003 (udf), Phi 78.45 against 79.02, max |dm| 0.27. The one inequality that
# IS a theorem -- Phi(core) <= Phi(udf), because core is the Phi-minimiser -- is
# asserted. So is the fact that the two points differ, so that nobody re-adds the
# false claim without this test objecting.
#
# NOT TESTED: a fixed lambda^2 of 0.1 or 0.01 from the COLD start. Neither
# solver reaches anything sensible there (udf pinned: chi2 211 and 76 with 9 and
# 23 cells on the bounds; core :map runs to its 120-step cap unsettled). The
# gate never does this -- it warm-starts each rung from the one above -- so the
# cold case is not a use of either solver, and it costs minutes.
using Test, Printf, JLD2, LinearAlgebra, SparseArrays, Statistics

const T2_STAGE0 = truth_path("stage0_synth_3P.jld2")

if isempty(T2_STAGE0)
    @info("SKIPPED test_two_solvers: no Stage 0 artefact for 3P",
          searched = truth_searched("stage0_synth_3P.jld2"))
else
    include(joinpath(ROOT, "src", "occam_core.jl"))
    include(joinpath(ROOT, "fieldrun", "common", "occam_udf.jl"))
    const OC2 = OccamCore
    const OU2 = OccamUDF
    const T2_B2 = 0.1                     # Β2 in both files; asserted below

    function t2_build()
        A = load(T2_STAGE0)
        SK = OC2.SK
        ρ0 = fill(100.0, length(A["z"])); ρ0[A["z"] .< 0] .= 1e12
        aem = SK.dBzdt(; timeslow=A["times_low"], ramplow=A["ramp_low"],
            zRxlow=A["z_rx"], zTxlow=A["z_tx"], timeshigh=A["times_high"],
            ramphigh=A["ramp_high"], zRxhigh=A["z_rx"], zTxhigh=A["z_tx"],
            rRx=A["r_rx"], rTx=A["r_tx"], z=copy(A["z"]), ρ=ρ0,
            lowpassfcs=A["lowpass_fc"], calcjacobian=true)
        aem.dlow=copy(A["d_low"]); aem.dhigh=copy(A["d_high"])
        aem.σlow=copy(A["sigma_low"]); aem.σhigh=copy(A["sigma_high"])
        aem.selectlow=copy(A["select_low"]); aem.selecthigh=copy(A["select_high"])
        aem.ndatalow=Int(A["ndata_low"]); aem.ndatahigh=Int(A["ndata_high"])
        sg = vcat(aem.σlow[aem.selectlow], aem.σhigh[aem.selecthigh])
        aem.W = sparse(Diagonal(1 ./ sg)); aem.res = zeros(length(sg))
        aem.J = zeros(length(sg), length(aem.ρ)-1)
        zall = A["zall"]; n = length(aem.ρ)-1
        R = OC2.makeR1(n)
        wt, wb = 7.5, 23.5
        dzc = diff(vcat(0.0, collect(Float64, zall)))
        ct = vcat(0.0, collect(Float64, zall)[1:end-1]); cb = collect(Float64, zall)
        ov = [max(0.0, min(cb[i], wb) - max(ct[i], wt)) for i in 1:n]
        fixidx = findall(>(1e-9), ov)
        dzeff = copy(dzc); dzeff[fixidx] .= ov[fixidx]
        (aem=aem, n=n, ndata=A["ndata"], R=R, RtR=Matrix(R'R), m0=fill(-2.0, n),
         fixidx=fixidx, free=setdiff(1:n, fixidx), L=sum(dzeff[fixidx]))
    end

    # The penalised objective and its Newton system, written out here so that
    # both solvers are checked against the same formula and not against each
    # other. Phi = chi2 + l2 (|Rm|^2 + b2 |m - m0|^2).
    t2_pen(b, l2, m) = l2 * (sum(abs2, b.R*m) + T2_B2 * sum(abs2, m .- b.m0))
    function t2_newton(b, l2, m)
        χ = OC2.chi2(b.aem, m; computeJ=true)
        JtW = b.aem.J' * b.aem.W; Wr = b.aem.W * b.aem.res
        H = JtW*JtW' .+ l2 .* b.RtR; H[diagind(H)] .+= l2*T2_B2
        g = JtW*Wr .+ l2 .* (b.RtR*m) .+ l2*T2_B2 .* (m .- b.m0)
        χ, H, g
    end
    t2_interior(m, LO, HI) = (m .> LO + 1e-9) .& (m .< HI - 1e-9)

    @testset "two solvers: one Newton system, two objectives" begin
        b = t2_build()
        LO, HI = -3.0, 0.30103
        @test OC2.Β2 == T2_B2 == OU2.Β2
        @test collect(OC2.Λ2) == collect(OU2.Λ2)
        @test OC2.ALPHAS == OU2.ALPHAS

        # COST SPLIT, decided 1 Dec 2026. The STRUCTURAL claims -- same
        # constants, same Newton system, the hand-built step -- are one Jacobian
        # and one linear solve each, seconds, and they are the heart of "one
        # Newton system". The two CONVERGED comparisons need full solves and run
        # 5-10 minutes against the rest of this suite's 97 seconds, so they sit
        # behind RUN_SLOW_TESTS.
        #
        # NOT all-or-nothing, deliberately. With the whole testset gated, a
        # solver edit that broke the Newton system would ship unnoticed until
        # somebody remembered the flag -- the same failure as a test nobody
        # runs. The cheap half runs every time.
        T2_SLOW = get(ENV, "RUN_SLOW_TESTS", "") in ("1", "true", "yes")
        T2_SLOW || @info("test_two_solvers: the two CONVERGED comparisons are " *
                         "skipped (5-10 min); RUN_SLOW_TESTS=1 runs them. The " *
                         "Newton-system checks below always run.")

        # ---- 1. same algorithm: full-ladder :minimise, bit for bit  [SLOW]
        @printf("  %-28s %-6s %12s %12s %10s %10s\n", "", "C (S)", "core chi2", "udf chi2", "rel chi2", "max dm")
        for C in (T2_SLOW ? (0.21, 0.30) : ())
            v = log10(C / b.L)
            mc, chic = OC2.with_bounds(LO, HI) do
                r = OC2.occam(b.aem, fill(-2.0, b.n), b.m0, b.R, b.ndata;
                              fixidx=b.fixidx, fixval=v, mode=:minimise, ctype=:uniform)
                (r[1], r[2])
            end
            mu, chiu = OU2.occam(b.aem, fill(-2.0, b.n), b.m0, b.R, b.ndata;
                                 fixidx=b.fixidx, fixval=v, mode=:minimise,
                                 ctype=:uniform, bounds=OU2.Bounds(LO, HI))
            rel = abs(chic - chiu)/chic; dm = maximum(abs.(mc .- mu))
            @printf("  %-28s %-6.3g %12.6f %12.6f %10.2e %10.2e\n", "full-ladder :minimise", C, chic, chiu, rel, dm)
            @test rel <= 1e-10
            @test dm  <= 1e-10
            @test maximum(abs.(mc[b.fixidx] .- v)) < 1e-9
            @test maximum(abs.(mu[b.fixidx] .- v)) < 1e-9
        end

        # ---- 2. same Newton system at fixed lambda^2, from the identical start
        C = 0.21; v = log10(C / b.L)
        ms = fill(-2.0, b.n); ms[b.fixidx] .= v; clamp!(ms, LO, HI)
        for l2 in (10.0, 1.0, 0.1, 0.01)
            χ0, H, g = t2_newton(b, l2, ms)
            Hff = Symmetric(H[b.free, b.free]); gf = g[b.free]
            Δ = -(cholesky(Hff) \ gf)
            # udf: one pinned step is m + alpha*Delta, alpha in ALPHAS, exactly
            mu1, _ = OU2.occam(b.aem, copy(ms), b.m0, b.R, b.ndata; fixidx=b.fixidx,
                               fixval=v, mode=:minimise, ctype=:uniform,
                               bounds=OU2.Bounds(LO, HI), lambda2=l2, nsteps=1)
            ok = t2_interior(mu1, LO, HI)[b.free]
            αhat = ((mu1 .- ms)[b.free])[ok] ./ Δ[ok]
            α = mean(αhat)
            @printf("  %-28s l2=%-5.3g alpha-hat %.12f spread %.1e (%d interior cells)\n",
                    "udf one step vs hand Newton", l2, α, maximum(αhat) - minimum(αhat), count(ok))
            @test maximum(αhat) - minimum(αhat) < 1e-10
            @test minimum(abs.(α .- collect(OU2.ALPHAS))) < 1e-10
        end
        # core :map: its first accepted step is the hand-predicted LM step. :map
        # forces nsteps >= NSTEPS_MAP, so the step is read off the verbose trace.
        for l2 in (10.0, 1.0)
            χ0, H, g = t2_newton(b, l2, ms)
            Hff = Symmetric(H[b.free, b.free]); gf = g[b.free]
            Φ0 = χ0 + t2_pen(b, l2, ms)
            pred = nothing; μ = OC2.MU0
            while pred === nothing && μ <= OC2.MU_MAX
                Hμ = Matrix(Hff); Hμ[diagind(Hμ)] .+= μ
                Δμ = -(cholesky(Symmetric(Hμ)) \ gf); t = 1.0
                for _ in 1:OC2.NLS_TRIES
                    mn = copy(ms); mn[b.free] .+= t .* Δμ; mn[b.fixidx] .= v; clamp!(mn, LO, HI)
                    χn = OC2.chi2(b.aem, mn); Φn = χn + t2_pen(b, l2, mn)
                    if Φn < Φ0 - max(OC2.PHI_RTOL*abs(Φ0), 1e-12); pred = (χn/b.ndata, Φn); break; end
                    t *= OC2.LS_SHRINK
                end
                μ = min(μ*OC2.MU_UP, OC2.MU_MAX)
            end
            tf = tempname()
            open(tf, "w") do io
                redirect_stdout(io) do
                    OC2.with_bounds(LO, HI) do
                        OC2.occam(b.aem, copy(ms), b.m0, b.R, b.ndata; fixidx=b.fixidx,
                                  fixval=v, mode=:map, ctype=:uniform, lambda2=l2, verbose=true)
                    end
                end
            end
            line = first(readlines(tf)); rm(tf)
            m1 = match(r"step\s+1\s+chi2\s+([0-9.eE+-]+)\s+phi\s+([0-9.eE+-]+)", line)
            @test m1 !== nothing
            got = (parse(Float64, m1[1]), parse(Float64, m1[2]))
            @printf("  %-28s l2=%-5.3g hand chi2/N %.3f phi %.3f | core %s\n",
                    "core :map step 1 vs hand LM", l2, pred[1], pred[2], strip(line))
            @test isapprox(got[1], pred[1]; rtol=2e-3)   # printed to 3 decimals
            @test isapprox(got[2], pred[2]; rtol=2e-3)
        end

        # ---- 3/4. converged at fixed lambda^2: core sits on Phi's minimum, udf
        #           on chi2's descent; Phi(core) <= Phi(udf), and the two differ
        @printf("  %-6s %-5s | %10s %10s | %10s %10s | %9s %9s | %7s\n",
                "C", "l2", "chi2 core", "chi2 udf", "phi core", "phi udf", "|gPhi| c", "|gPhi| u", "max dm")
        # [SLOW] the converged comparison: Phi-minimiser against chi2-minimiser
        for C in (T2_SLOW ? (0.21, 0.30) : ()), l2 in (10.0, 1.0)
            v = log10(C / b.L)
            mc, chic, _, nfo = OC2.with_bounds(LO, HI) do
                OC2.occam(b.aem, fill(-2.0, b.n), b.m0, b.R, b.ndata; fixidx=b.fixidx,
                          fixval=v, mode=:map, ctype=:uniform, lambda2=l2, info=true)
            end
            mu, chiu = OU2.occam(b.aem, fill(-2.0, b.n), b.m0, b.R, b.ndata;
                                 fixidx=b.fixidx, fixval=v, mode=:minimise, ctype=:uniform,
                                 bounds=OU2.Bounds(LO, HI), lambda2=l2)
            _, _, gc = t2_newton(b, l2, mc); _, _, gu = t2_newton(b, l2, mu)
            kc = b.free[t2_interior(mc, LO, HI)[b.free]]; ku = b.free[t2_interior(mu, LO, HI)[b.free]]
            Φc = chic + t2_pen(b, l2, mc); Φu = chiu + t2_pen(b, l2, mu)
            dm = maximum(abs.(mc .- mu))
            @printf("  %-6.3g %-5.3g | %10.5f %10.5f | %10.5f %10.5f | %9.2e %9.2e | %7.3f\n",
                    C, l2, chic, chiu, Φc, Φu, norm(gc[kc]), norm(gu[ku]), dm)
            @test nfo.settled
            @test norm(gc[kc]) < 0.1            # core is stationary on Phi (measured 2e-3 .. 1.5e-2)
            @test Φc <= Φu + 1e-9              # the Phi-minimiser has the lower Phi
            @test dm > 0.01                    # and the two points are NOT the same point
            @test maximum(abs.(mc[b.fixidx] .- v)) < 1e-9
            @test maximum(abs.(mu[b.fixidx] .- v)) < 1e-9
        end
    end
end
