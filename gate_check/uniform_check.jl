#!/usr/bin/env julia
# uniform_check.jl -- the MANIFEST CHECK. "DONE" is printed only by this.
#
# Every item the manifest promises is verified to exist, be non-empty and, for
# every edge under every rule, to rest on a VALID BRACKET: the admissible end
# below its threshold and the rejected end above it. That assertion exists
# because a bracket valid for the absolute rule need not be valid for the
# relative one -- on 3P, 0.3582 S is admissible at 45.84 and rejected at
# 29.06 -- and seeding both from one bracket produced a relative "edge" that
# was an artefact. The first check passed that file as complete.
using JLD2, Printf
const OUT = length(ARGS) >= 1 ? ARGS[1] : error("usage: uniform_check.jl <run folder>")
const COLS = ("3P","3S","2Pv2","2Sv2")
# Bracket ends are stored ROUNDED (0.3582) while the solve that priced them
# was at the full value (0.358195): a log10-ratio of 6.1e-6, which a 1e-6
# tolerance rejects. That read as "no chi2 recorded for the admissible end" on
# 3P's upper edge, whose chi2 of 40.3693 was in the profile the whole time.
# 2.3e-4 in log10 is 0.05% in C -- far below the closest node spacing (10%)
# and far below the 3% bracket-width stopping rule, so it cannot match the
# wrong solve.
const CTOL = 2.3e-4
fails = String[]
note(m) = (push!(fails, m); println("  FAIL  ", m))
ok(m)   = println("  ok    ", m)

function chi_at(col, C)
    best = (Inf, NaN)
    for f in filter(x->startswith(x,"shard_$(col)_"), readdir(OUT))
        d = load(joinpath(OUT,f))
        for i in eachindex(d["C"])
            isnan(d["lambda2"][i]) && continue
            abs(log10(d["C"][i]/C)) < CTOL && d["lambda2"][i] < best[1] &&
                (best = (d["lambda2"][i], d["chi2"][i]))
        end
    end
    best[2]
end

# After the first rung, a bracket end is a BISECTION TRIAL, not a profile
# node, so chi_at cannot find it and the check took the "chi2 not in the
# profile" branch and called it ok. Twelve of thirteen edges went that way:
# the bracket-validity assertion was skipped on almost every edge it existed
# for, and DONE meant only that files were present. The trials' chi2 are
# recorded in the same artefact under starts_<end>, so look there too, and
# FAIL rather than pass when a bracket end cannot be priced at all.
function chi_at_trial(d, C)
    for k in ("starts_upper", "starts_lower")
        haskey(d, k) || continue
        for s in d[k]
            Cs = s isa NamedTuple ? s.C : first(s)
            cs = s isa NamedTuple ? s.chi2 : s[2]
            (Cs > 0 && abs(log10(Cs / C)) < CTOL) && return cs
        end
    end
    NaN
end
function chi_any(d, col, C)
    c = chi_at(col, C)
    isnan(c) ? chi_at_trial(d, C) : c
end

println("MANIFEST CHECK -- $OUT\n")
for col in COLS
    # A pre---rule artefact stores a relative edge found on the ABSOLUTE
    # bracket; that edge is a known artefact, not a result, and a later
    # `_rel` run supersedes it. Where the `_rel` file exists, read only the
    # absolute rule from the original. Where it does not -- 2Sv2 -- the stale
    # relative edge stays visible and stays a failure, which is correct: it
    # has no valid bracket and no re-run yet.
    hasrel = isfile(joinpath(OUT, "bisect_$(col)_rel.jld2"))
    for (suffix, rules) in (("", hasrel ? ("abs",) : ("abs","rel")), ("_rel", ("rel",)))
        f = joinpath(OUT, "bisect_$(col)$(suffix).jld2")
        isfile(f) || continue
        filesize(f) > 0 || (note("$col$suffix: artefact is empty"); continue)
        d = load(f)
        for e in ("upper","lower"), rule in rules
            k = "edge_$(rule)_$e"
            haskey(d, k) || continue
            # Artefacts written before --rule existed store `bracket_<end>`;
            # those written after store `bracket_<rule>_<end>`. Accept either,
            # and say which, rather than report missing data that is present.
            bk = haskey(d, "bracket_$(rule)_$e") ? "bracket_$(rule)_$e" :
                 haskey(d, "bracket_$e") ? "bracket_$e" : ""
            isempty(bk) && (note("$col $e $rule: no bracket recorded"); continue)
            Ca, Cr = d[bk]
            thr = rule == "abs" ? d["threshold_abs"] : d["threshold_rel"]
            ca, cr = chi_any(d, col, Ca), chi_any(d, col, Cr)
            if isnan(ca) || isnan(cr)
                note("$col $e $rule: BRACKET NOT VALIDATED -- no chi2 recorded for " *
                     (isnan(ca) ? "the admissible end $(round(Ca,sigdigits=6))" : "") *
                     (isnan(ca) && isnan(cr) ? " and " : "") *
                     (isnan(cr) ? "the rejected end $(round(Cr,sigdigits=6))" : "") *
                     ", in neither the profile shards nor starts_$e")
            elseif ca <= thr && cr > thr
                ok("$col $e $rule edge $(d[k]) S, bracket valid ($(round(ca,digits=2)) <= $(round(thr,digits=2)) < $(round(cr,digits=2)))")
            else
                note("$col $e $rule: INVALID BRACKET -- admissible end chi2 $(round(ca,digits=3)), rejected end $(round(cr,digits=3)), threshold $(round(thr,digits=3))")
            end
        end
        if haskey(d,"models") && !isempty(d["models"])
            ok("$col$suffix: $(length(d["models"])) models saved")
        elseif get(d, "models_missing", false)
            note("$col$suffix: NO MODELS -- $(get(d,"provenance","no provenance recorded"))")
        else
            note("$col$suffix: no models saved")
        end
        haskey(d,"end_lower") && haskey(d,"end_upper") ? ok("$col$suffix: ends recorded ($(d["end_lower"]) / $(d["end_upper"]))") :
            note("$col$suffix: ends not recorded")
    end
    any(f->startswith(f,"shard_$(col)_"), readdir(OUT)) ? ok("$col: profile shards present") :
        note("$col: no profile shards")
end
f = joinpath(OUT,"overlap_3P_3S.jld2")
isfile(f) && filesize(f) > 0 ? ok("overlap_3P_3S present") : note("overlap_3P_3S missing or empty")
isfile(joinpath(OUT,"MANIFEST.md")) ? ok("MANIFEST.md present") : note("MANIFEST.md missing")

println()
if isempty(fails)
    println("DONE -- every manifest item present and every bracket valid")
else
    @printf("%d FAILURE(S):\n", length(fails)); for m in fails; println("  - ", m); end
    exit(1)
end
