# truthpath.jl -- find a stored reference truth, wherever this clone keeps it.
#
# Three tests compare against a SYNTHETIC reference column produced earlier:
#
#   test_paper_3P.jl        truth_murray3P.jld2   does paper_3P.toml still
#                                                 reproduce the paper's column?
#   test_gate_solver.jl     truth_murray3.jld2    is the conductance met at the
#   test_cond_constraint.jl truth_murray3.jld2    constrained optimum?
#
# All three skipped in every run on 30 Nov 2026, on main and on every branch,
# and had been skipping long enough that nobody noticed. The references were
# NOT missing: each test hardcoded ONE path, and none of those paths is where
# this layout keeps the file.
#
#   test_paper_3P      joinpath(ROOT, "..", "synthetics", "outputs", ...)
#                      with ROOT = <repo>/synthetics, so <repo>/synthetics/
#                      outputs/ -- a directory this repository does not have.
#                      The file is in the PARENT tree's synthetics/outputs/.
#   the other two      joinpath(HERE, "..", "data", "truth_murray3.jld2"),
#                      and data/ carries truth_murray3P and truth_murray3S but
#                      no truth_murray3.
#
# So this is a resolver, not a generator. REBUILDING the reference from the
# same config would compare the config with itself and pass unconditionally,
# which is worse than skipping: the paper_3P test exists precisely to catch a
# recovered parameter drifting.
#
# Order, first hit wins:
#   1. $SYNTH_TRUTH_DIR/<name>      an explicit override, for CI or an archive
#   2. <repo>/data/<name>           where this repository's own truths live
#   3. <repo>/../synthetics/outputs/HYP_SYNTH/<name>
#                                   where the generator wrote them, outside the
#                                   repository, which is why they are not in a
#                                   clone
#
# Returns "" when none is present, so a caller can still skip loudly. The
# references are synthetic products, not field data, so there is no rule
# against committing one as a fixture -- but they are unpublished, and putting
# one in a public repository is a release decision, not a test fix.

"The first existing stored truth named `name`, or \"\" if none. See the header."
function truth_path(name::AbstractString; root = normpath(joinpath(@__DIR__, "..")))
    cands = String[]
    d = get(ENV, "SYNTH_TRUTH_DIR", "")
    isempty(d) || push!(cands, joinpath(d, name))
    push!(cands, joinpath(root, "data", name))
    push!(cands, joinpath(root, "..", "synthetics", "outputs", "HYP_SYNTH", name))
    for c in cands
        isfile(c) && return normpath(c)
    end
    ""
end

"Every place `truth_path` looked, for a skip message that says where to put it."
function truth_searched(name::AbstractString; root = normpath(joinpath(@__DIR__, "..")))
    d = get(ENV, "SYNTH_TRUTH_DIR", "")
    [normpath(c) for c in vcat(isempty(d) ? String[] : [joinpath(d, name)],
        [joinpath(root, "data", name),
         joinpath(root, "..", "synthetics", "outputs", "HYP_SYNTH", name)])]
end
