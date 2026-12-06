#!/usr/bin/env julia
# true_conductance.jl -- C_true for a window, from the truth alone.
#
#   julia --project=. gate_check/true_conductance.jl <truth.jld2> <top> <base>
#
# The sum of sigma_bulk * dz over the window on the truth's own 0.25 m grid --
# byte for byte the convention truecheck.jl uses (its line 110), so a number
# from here and a number from there are the same quantity. No solve, no Stage 0,
# so a sweep can price a dozen variants in a second. Prints C in S.
using JLD2, Printf
length(ARGS) == 3 || error("usage: true_conductance.jl <truth.jld2> <top> <base>")
tf = ARGS[1]; wtop = parse(Float64, ARGS[2]); wbot = parse(Float64, ARGS[3])
T = load(tf); zt = T["z"]; dzt = T["dz"]; sb = T["σ_bulk"]
C = sum(sb[i]*dzt for i in eachindex(zt) if wtop <= zt[i] < wbot)
@printf("%.6f\n", C)
