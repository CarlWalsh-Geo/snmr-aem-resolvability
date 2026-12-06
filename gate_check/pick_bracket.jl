#!/usr/bin/env julia
# pick_bracket.jl -- the edge bracket a profile supports, for an unattended job.
#
#   julia --project=. gate_check/pick_bracket.jl <folder> <col> [upper|lower]
#
# Prints "adm,rej" ready for uniform_bisect.jl's --upper / --lower, or exits
# non-zero with a reason. ABSOLUTE rule only (N + 3.84), which is what an
# overnight queue runs; the relative rule needs a profile minimum and is
# seeded by hand.
#
# WHY A SCRIPT. An edge seeded from a bracket that is not a bracket produces a
# number that looks like an edge and is not one -- that is how 3P's relative
# "edge" came to be an artefact of a bracket borrowed from the absolute rule.
# A queue that picks its own brackets must prove each one before it bisects:
# the admissible end at or below the threshold, the rejected end above it, and
# no solved value in between. Nothing here reads the truth.
using JLD2, Printf
include(joinpath(@__DIR__, "uniform_verdict.jl")); using .UniformVerdict
length(ARGS) >= 2 || error("usage: pick_bracket.jl <folder> <col> [upper|lower]")
const OUT = ARGS[1]; const COL = ARGS[2]
const SIDE = length(ARGS) >= 3 ? ARGS[3] : "upper"
# A FOURTH ARGUMENT, the lambda2 floor. The smooth-model edge admits a value
# only if it fits with a model at least as smooth as this rung, so its bracket
# is a different pair from the all-rungs one -- on 3P, 0.358195 S is
# admissible over all rungs and rejected using only rungs at 1 or above.
# Picking the floored bracket from the all-rungs verdict would seed the
# bisection outside its own bracket, which is exactly how the relative-rule
# edges became artefacts in November.
const LAM2MIN = length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : 0.0
# A FIFTH ARGUMENT, the RULE. The shard stores the ABSOLUTE threshold, and
# this labelled everything with it even when the bisection that followed used
# the relative rule -- so a relative bisection was seeded from an ABSOLUTE
# bracket. That is the defect that made November's relative edges artefacts,
# reappearing by a different route: fixed for the lambda2 floor and missed for
# the rule. Under "rel" the threshold is this profile's own minimum + 3.84.
const RULE = length(ARGS) >= 5 ? ARGS[5] : "abs"
RULE in ("abs","rel") || error("rule must be abs or rel")
SIDE in ("upper","lower") || error("side must be upper or lower")

sh = filter(x -> startswith(x, "shard_$(COL)_"), readdir(OUT))
isempty(sh) && (println(stderr, "no profile shards for $COL in $OUT"); exit(2))

# IN A FUNCTION. `thr = ...` inside a bare top-level `for` gets a NEW local
# every iteration -- Julia's soft scope -- so thr would have stayed NaN and
# every comparison against it false, which reads as "nothing admissible".
# This is the fourth time in this project; the fix is always a function.
#
# LABELS COME FROM UniformVerdict, not from a chi2 comparison here. Requiring
# the final lambda2 rung, as this script first did, discards every value that
# was REJECTED-FAR -- abandoned early precisely BECAUSE it was far above the
# threshold. Those are exactly the rejected ends an upper bracket needs, so
# every upper edge looked unbracketed.
function scan(out, shards; thr_ = NaN, floor_ = 0.0)
    pooled = Dict{Float64,Vector{Tuple{Float64,String}}}(); thr = thr_
    for f in shards
        d = load(joinpath(out, f))
        isnan(thr) && (thr = d["threshold"])
        for i in eachindex(d["C"])
            C = d["C"][i]
            # only rungs at or above the floor count toward the verdict
            isnan(d["lambda2"][i]) || d["lambda2"][i] >= floor_ - 1e-9 || continue
            push!(get!(pooled, C, Tuple{Float64,String}[]),
                  (d["chi2"][i], normalise_status(d["status"][i])))
        end
    end
    (Dict(C => label(C, r, thr) for (C, r) in pooled), thr)
end
verd, thr = scan(OUT, sh; floor_ = LAM2MIN)
if RULE == "rel"
    # THE SAME chiref THE BISECTOR WILL USE. uniform_bisect.jl takes the
    # profile minimum over the FINAL lambda2 rung, not over the floored set,
    # so computing it here from rungs above the floor would pick a bracket
    # against one threshold and then bisect against another.
    vall, _ = scan(OUT, sh; floor_ = 0.0)
    best = minimum([v.chi2 for v in values(vall) if isfinite(v.chi2)]; init = Inf)
    isfinite(best) || (println(stderr, "$COL: no finite chi2, cannot set a relative threshold"); exit(2))
    thr = best + 3.84
    verd, _ = scan(OUT, sh; thr_ = thr, floor_ = LAM2MIN)
end
isempty(verd) && (println(stderr, "no solves recorded for $COL in $OUT"); exit(2))

Cs = sort(collect(keys(verd)))
adm = [C for C in Cs if verd[C].label == "ADMISSIBLE"]
isempty(adm) && (println(stderr, "$COL: nothing admissible at threshold $(round(thr,digits=2))"); exit(3))

# A rejected end must be NOT ADMITTED. An UNRESOLVED value is not a rejection
# -- it is a solve that ran out of work while still descending -- so it can
# never close a bracket, and `unreachable` is not evidence of anything.
rejected(C) = verd[C].label == "NOT ADMITTED"
if SIDE == "upper"
    a = maximum(adm)
    r = findfirst(C -> C > a && rejected(C), Cs)
    r === nothing && (println(stderr, "$COL upper: no NOT ADMITTED value above $a; edge not bracketed"); exit(4))
    @printf("%.6g,%.6g\n", a, Cs[r])
else
    a = minimum(adm)
    r = findlast(C -> C < a && rejected(C), Cs)
    r === nothing && (println(stderr, "$COL lower: no NOT ADMITTED value below $a; edge not bracketed"); exit(4))
    @printf("%.6g,%.6g\n", a, Cs[r])
end
