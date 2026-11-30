# uniform_verdict.jl -- ONE place that turns solves into labels.
#
# Ruled 24 Nov 2026, after a review found the verdict logic did not implement
# the rules it was documented with. The rule is now deliberately simple:
#
#   At each conductance take the LOWEST chi2 over every solve there -- every
#   solve is an upper bound on the true minimum, so the lowest is the best
#   evidence and a median can reject a value another start has already proved
#   admissible.
#
#   chi2 <= threshold  ->  ADMISSIBLE, and that is CONCLUSIVE.
#   chi2 >  threshold  ->  NOT ADMITTED. Never "proved rejected": the
#                          manuscript says a rejection is the result of a local
#                          search, and so does this code.
#
#   The status of the BEST solve travels with the label (finished, stalled,
#   budget, cap). If that solve stopped on a budget or a step cap AND its chi2
#   is within a factor of two of the threshold, the label is UNRESOLVED and the
#   edge is reported as a bracket, not a number.
#
# Six defects this replaces, all found by review on 24 Nov:
#   1 uniform_check.jl was written, used, reported -- and never committed.
#   2 ladder() cached chi2 alone, so a budget stop could be counted rejected.
#   3 the band decision took the median of three starts, not the minimum.
#   4 uniform_edges.jl never passed repeat starts, so the band rule never ran.
#   5 REJECTED-FAR, a heuristic early stop, was reported as a rejection.
#   6 the 400-step cap was labelled "other" and treated as a firm verdict.
module UniformVerdict
export best_solve, label, LabelResult, normalise_status, verdicts_from_shard

"""
    normalise_status(s) -> String

The gate writes one status vocabulary and this module was written against
another, so `st in ("budget","cap","far")` could never match a real artefact:
uniform_gate.jl writes "converged", "stall", "budget", "other", "threw" and
"unreachable". Defect 6 -- the 400-step cap treated as a firm verdict -- was
therefore still live after the rewrite that claimed to fix it, because
"other" IS that cap (not converged, not stalled, under the forward budget,
so it stopped on nsteps) and "other" was in neither set.

Translating in ONE function keeps the rule single, which was the point of
this module. Anything unrecognised maps to "none", which is never conclusive.
"""
function normalise_status(s)
    t = String(s)
    t == "converged"   ? "finished" :
    t == "stall"       ? "stalled"  :
    t == "budget"      ? "budget"   :
    t == "other"       ? "cap"      :   # nsteps = 400 reached
    t == "far"         ? "far"      :
    t in ("finished","stalled","cap") ? t :
    "none"                               # threw, unreachable, anything new
end

"""
    verdicts_from_shard(d, threshold) -> Dict{Float64,LabelResult}

Label every conductance in one shard dictionary, pooling all lambda2 rungs and
all starts, with statuses normalised. This is the only way callers should turn
a shard into verdicts.
"""
function verdicts_from_shard(d, threshold)
    rows = Dict{Float64,Vector{Tuple{Float64,String}}}()
    for i in eachindex(d["C"])
        C = d["C"][i]
        push!(get!(rows, C, Tuple{Float64,String}[]),
              (d["chi2"][i], normalise_status(d["status"][i])))
    end
    Dict(C => label(C, r, threshold) for (C, r) in rows)
end

"The best (lowest chi2) solve at one conductance, with its status."
struct LabelResult
    C::Float64
    chi2::Float64
    status::String        # finished | stalled | budget | cap | far | none
    label::String         # ADMISSIBLE | NOT ADMITTED | UNRESOLVED | unreachable
    conclusive::Bool      # true only for ADMISSIBLE
end

"""
    best_solve(rows) -> (chi2, status)

`rows` is any iterable of `(chi2, status)` for one conductance, across every
lambda2, start and shard. Returns the lowest finite chi2 and the status of
THAT solve. A value with no finite chi2 returns (Inf, "none").
"""
function best_solve(rows)
    bc = Inf; bs = "none"
    for (c, s) in rows
        (isfinite(c) && c < bc) && (bc = c; bs = String(s))
    end
    (bc, bs)
end

"""
    label(C, rows, threshold) -> LabelResult

The whole rule, in one function, so there is no second place to disagree.
"""
function label(C::Real, rows, threshold::Real)
    chi, st = best_solve(rows)
    if !isfinite(chi)
        return LabelResult(C, chi, st, "unreachable", false)
    elseif chi <= threshold
        return LabelResult(C, chi, st, "ADMISSIBLE", true)       # conclusive
    elseif st in ("budget", "cap", "far") && chi < 2*threshold
        # the solve ran out of work while still descending, and it is close
        # enough that finishing it could change the answer
        return LabelResult(C, chi, st, "UNRESOLVED", false)
    else
        return LabelResult(C, chi, st, "NOT ADMITTED", false)
    end
end
end
