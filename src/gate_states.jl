# gate_states.jl -- the three states a gate node can be in, and why there are
# three rather than two.
#
# A uniform-gate node's chi2 is the MINIMUM over the lambda^2 rungs that are on
# disk, and not every node has the same rungs. uniform_gate.jl --lam2min runs
# only the smooth end of the ladder, and the smoothest rung is systematically
# the worst, so such a node's chi2 is an UPPER BOUND on what the full ladder
# would reach. Comparing an upper bound against the threshold and writing
# REJECTED is unsafe in the direction that narrows the band and makes
# certification look easier.
#
# Measured on 1 Dec 2026 by re-pricing the two one-rung nodes in the gate of
# record, each of which reproduced its stored lambda2 = 10 value exactly:
#
#   3S   at 1.400 S   50.8163 -> 45.2873 -> 40.2059 -> 36.7321   threshold 45.84
#   2Sv2 at 6.400 S   79.2081 -> 52.0691 -> 46.5086 -> 46.0958   threshold 45.84
#
# 3S's verdict flips: admissible from the second rung on, ending 9.1 BELOW the
# threshold rather than 5.0 above it, and it was the first rejection above that
# column's top admissible node. 2Sv2's holds, with its margin cut from 33.4 to
# 0.26 -- inside the project's measured run-to-run spread.
#
# THE CUT-OFF IS THE GATE'S OWN. uniform_gate.jl abandons a value as
# REJECTED-FAR when chi2 exceeds 2 x threshold and the last rung bought less
# than a factor of two, so a node short-priced for that reason was decided, not
# skimped. Above 2 x threshold a short price is still a rejection. Without this
# line, rung count alone marked 3S nodes at chi2 4953 through 142264
# "indeterminate".
#
# DO NOT EXTRAPOLATE. The first version of this rule measured the largest drop
# the ladder buys on a column's full-ladder nodes and only called a node
# indeterminate if subtracting that crossed the threshold. It is not
# conservative: 2Sv2 at 6.4 S dropped 27.1 by lambda2 = 1 alone against a
# column maximum of 16.23, because the drop is largest near the edge, which is
# exactly where the short-priced nodes are. ladder_worth is reported -- it says
# how much is at stake -- and rules nothing out.
module GateStates

export classify_nodes, ladder_worth

"""
    classify_nodes(chi2, nrungs, tabs) -> (adm, indet, short, nfull, farlev)

Three states per node, from each node's best `chi2` and the number of lambda^2
rungs `nrungs` it was priced on. `tabs` is the absolute threshold,
ndata + 3.84.

  adm    chi2 <= tabs. The rungs it has are enough to admit it.
  indet  priced on fewer rungs than the best-priced node on this column, and
         tabs < chi2 <= 2*tabs. An upper bound above the line decides nothing.
  short  priced on fewer rungs, whatever its chi2 -- reported, not a verdict.

A node is rejected when it is neither `adm` nor `indet`. `adm` and `indet` are
mutually exclusive.
"""
function classify_nodes(chi2::AbstractVector{<:Real}, nrungs::AbstractVector{<:Integer},
                        tabs::Real)
    length(chi2) == length(nrungs) ||
        throw(ArgumentError("chi2 has $(length(chi2)) entries, nrungs $(length(nrungs))"))
    nfull  = isempty(nrungs) ? 0 : maximum(nrungs)
    farlev = 2 * tabs
    short  = [n < nfull for n in nrungs]
    adm    = [isfinite(c) && c <= tabs for c in chi2]
    indet  = [short[i] && !adm[i] && isfinite(chi2[i]) && chi2[i] <= farlev
              for i in eachindex(chi2)]
    (adm = adm, indet = indet, short = short, nfull = nfull, farlev = farlev)
end

"""
    ladder_worth(chi2, nrungs, smoothest_chi2) -> Float64

The largest chi2 the lambda^2 ladder buys, over the nodes that have the full
ladder: the smoothest rung's chi2 minus the node's best. `smoothest_chi2[i]`
is the chi2 at the largest lambda^2 present for node i, or NaN if unknown.

Reported, never used to rule a node in or out -- see the header.
"""
function ladder_worth(chi2::AbstractVector{<:Real}, nrungs::AbstractVector{<:Integer},
                      smoothest_chi2::AbstractVector{<:Real})
    nfull = isempty(nrungs) ? 0 : maximum(nrungs)
    drops = Float64[]
    for i in eachindex(chi2)
        nrungs[i] == nfull || continue
        (isfinite(chi2[i]) && isfinite(smoothest_chi2[i])) || continue
        push!(drops, smoothest_chi2[i] - chi2[i])
    end
    isempty(drops) ? 0.0 : maximum(drops)
end

end # module
