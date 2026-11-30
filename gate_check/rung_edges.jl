#!/usr/bin/env julia
# rung_edges.jl -- the upper edge when only rungs at lambda2 >= floor count.
#
#   julia --project=. gate_check/rung_edges.jl <run folder> [col ...]
#
# THE QUESTION. The gate admits a conductance if ANY solve there fits. The
# winning solve is usually the lambda2 = 0.01 rung, which on these columns can
# sit below the number of data -- it fits the noise. So the published edge is
# partly a statement about how rough a model one is willing to accept. This
# re-derives the edge four times, admitting a value only if it fits with a
# model at least as smooth as each floor.
#
# PROFILE NODES ONLY. uniform_bisect.jl caches one chi2 per trial, at the final
# rung, so a bisection trial has no 10, 1 or 0.1 rung on disk. Counting a trial
# as "does not fit at lambda2 >= 1" would be reading missing data as evidence,
# so trials are excluded and the table says which nodes it used.
#
# NO NEW SOLVES. Where the saved nodes bracket the edge the bracket is
# reported; where they do not, the row says so and names what a bisection at
# that rung would need.
using JLD2, Printf
const HERE = @__DIR__
include(joinpath(HERE, "uniform_verdict.jl")); using .UniformVerdict
length(ARGS) >= 1 || error("usage: rung_edges.jl <run folder> [col ...]")
const OUT = ARGS[1]
const COLS = length(ARGS) >= 2 ? ARGS[2:end] : ["3P", "3S", "2Pv2", "2Sv2"]
const FLOORS = (10.0, 1.0, 0.1, 0.01)

"Per-conductance ladder from the PROFILE shards: lambda2 => lowest chi2 there."
function ladders(out, col)
    L = Dict{Float64,Dict{Float64,Float64}}(); thr = NaN
    for f in filter(x -> startswith(x, "shard_$(col)_") && endswith(x, ".jld2"), readdir(out))
        d = load(joinpath(out, f))
        isnan(thr) && (thr = d["threshold"])
        for i in eachindex(d["C"])
            isnan(d["lambda2"][i]) && continue
            isfinite(d["chi2"][i]) || continue
            C = round(d["C"][i], digits = 6); l2 = Float64(d["lambda2"][i])
            r = get!(L, C, Dict{Float64,Float64}())
            r[l2] = min(get(r, l2, Inf), Float64(d["chi2"][i]))
        end
    end
    (L, thr)
end

"Does C fit with a model at least as smooth as `floor`?"
fits_at(rungs, floor, thr) = any(((l2, c),) -> l2 >= floor - 1e-9 && c <= thr, pairs(rungs))

"Best (lowest) chi2 available at or above the floor, for reporting."
function best_at(rungs, floor)
    b = Inf
    for (l2, c) in rungs; l2 >= floor - 1e-9 && c < b && (b = c); end
    b
end

for col in COLS
    L, thr = ladders(OUT, col)
    if isempty(L); @printf("\n=== %-5s no profile shards in %s\n", col, OUT); continue; end
    Cs = sort(collect(keys(L)))
    @printf("\n=== %s   %d profile nodes, threshold %.2f   (bisection trials excluded: no coarse rungs on disk)\n",
            col, length(Cs), thr)
    @printf("  %-12s %-10s %-24s %-22s %s\n",
            "rungs used", "edge", "bracket (adm / rej)", "chi2 at those", "note")
    for fl in FLOORS
        adm = [C for C in Cs if fits_at(L[C], fl, thr)]
        if isempty(adm)
            @printf("  lambda2>=%-4g %-10s %-24s %-22s %s\n", fl, "none", "--", "--",
                    "nothing fits with a model this smooth")
            continue
        end
        a = maximum(adm)
        ri = findfirst(C -> C > a && !fits_at(L[C], fl, thr), Cs)
        if ri === nothing
            @printf("  lambda2>=%-4g %-10s %-24s %-22s %s\n", fl, "> $(round(a,sigdigits=4))",
                    "$(round(a,sigdigits=6)) / none", @sprintf("%.2f / --", best_at(L[a],fl)),
                    "every solved node above it also fits; NOT BRACKETED, needs a rung-$(fl) bisection")
        else
            r = Cs[ri]
            mid = 10^((log10(a) + log10(r))/2)
            @printf("  lambda2>=%-4g %-10.4g %-24s %-22s %s\n", fl, mid,
                    "$(round(a,sigdigits=6)) / $(round(r,sigdigits=6))",
                    @sprintf("%.2f / %.2f", best_at(L[a],fl), best_at(L[r],fl)),
                    @sprintf("bracket %.1f%% wide, midpoint quoted", 100*(r-a)/a))
        end
    end
end
println()
