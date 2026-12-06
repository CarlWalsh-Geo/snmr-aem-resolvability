#!/usr/bin/env julia
# extract_end_model.jl -- a gate model as a conductivity, for stage2 --sigmafile.
#
#   julia --project=. gate_check/extract_end_model.jl <folder> <col> <C> <out.jld2>
#
# Takes the model the uniform-window gate solved at conductance C and writes it
# as {z, sigma} on the inversion grid, so Stage 2 can build the SNMR kernel on
# it. The question it serves: what water content would SNMR have returned had
# the ground been at an END of the admissible conductance range rather than at
# the pooled AEM median?
#
# ONLY AN ADMISSIBLE MODEL IS WRITTEN. A model from a NOT ADMITTED conductance
# is a model the data reject, and using it as a kernel would answer a question
# about ground the AEM has excluded. The verdict comes from UniformVerdict, so
# there is no second rule here.
#
# Of the solves at C, the one with the LOWEST chi2 is taken -- the same choice
# the verdict makes -- and its lambda2 and start are recorded in the file.
using JLD2, Printf
include(joinpath(@__DIR__, "uniform_verdict.jl")); using .UniformVerdict
length(ARGS) == 4 || error("usage: extract_end_model.jl <folder> <col> <C> <out.jld2>")
const OUT = ARGS[1]; const COL = ARGS[2]
const CT = parse(Float64, ARGS[3]); const DEST = ARGS[4]
const CTOL = 2.3e-4

function gather(out, col, C)
    rows = Tuple{Float64,String}[]          # (chi2, status) for the verdict
    best = (Inf, "", "", Float64[], Float64[])   # chi2, key, file, model, zall
    thr = NaN
    for f in readdir(out)
        (startswith(f, "shard_$(col)_") || startswith(f, "bisect_$(col)")) || continue
        endswith(f, ".jld2") || continue
        d = load(joinpath(out, f))
        haskey(d, "models") || continue
        za = get(d, "zall", Float64[])
        if haskey(d, "C")
            isnan(thr) && haskey(d, "threshold") && (thr = d["threshold"])
            for i in eachindex(d["C"])
                abs(log10(d["C"][i]/C)) < CTOL || continue
                push!(rows, (d["chi2"][i], normalise_status(d["status"][i])))
                k = "$(d["C"][i])_$(d["start"][i])_$(d["lambda2"][i])"
                if haskey(d["models"], k) && isfinite(d["chi2"][i]) && d["chi2"][i] < best[1]
                    best = (d["chi2"][i], k, f, d["models"][k], za)
                end
            end
        end
    end
    (rows, best, thr)
end

rows, best, thr = gather(OUT, COL, CT)
isempty(rows) && error("no solve recorded at C = $CT for $COL in $OUT")
isfinite(thr) || error("no threshold recorded in $OUT")
lab = label(CT, rows, thr)
@printf("C = %.6g  best chi2 %.4f (%s)  ->  %s\n", CT, lab.chi2, lab.status, lab.label)
lab.label == "ADMISSIBLE" || error("""
    C = $CT is $(lab.label) for $COL, not ADMISSIBLE.
      A model at a conductance the data reject is not a ground the AEM allows,
      so it must not become an SNMR kernel. Nothing written.""")
isempty(best[4]) && error("no model stored for the best solve at C = $CT (key $(best[2]))")
isempty(best[5]) && error("no zall recorded alongside the model at C = $CT")

m = collect(Float64, best[4]); za = collect(Float64, best[5])
length(m) == length(za) || error("model has $(length(m)) cells, zall $(length(za))")
σ = 10.0 .^ m
jldsave(DEST; z = za, sigma = σ, col = COL, C = CT, chi2 = best[1],
    threshold = thr, source_file = best[3], model_key = best[2],
    provenance = "uniform gate $(basename(OUT)) $COL C=$(CT) S chi2=$(round(best[1],digits=3))")
@printf("wrote %s\n  %d cells, sigma %.5f-%.5f S/m, from %s key %s\n",
        DEST, length(σ), minimum(σ), maximum(σ), best[3], best[2])
