# test_gate_states.jl -- the three states a gate node can be in.
#
# The fixtures are the REAL numbers from the gate of record and from
# re-pricing its two one-rung nodes on the full ladder, 1 Dec 2026. Nothing
# here is invented, so a test failure means the rule changed, not that a made
# up example drifted.
using Test
include(joinpath(ROOT, "src", "gate_states.jl")); using .GateStates

const TABS = 45.84      # ndata + 3.84, all four paper columns

@testset "a short-priced node above the threshold is indeterminate" begin
    # 3S, the gate of record. 1.4000 S is the one-rung node and the first
    # rejection above the top admissible node at 1.3622 S.
    chi2   = [39.475, 26.016, 27.379, 46.893, 46.183, 50.816, 119.416, 4953.122]
    nrungs = [     4,      4,      4,      1,      1,      1,       3,        2]
    st = classify_nodes(chi2, nrungs, TABS)
    @test st.nfull == 4
    @test st.farlev == 2 * TABS
    @test st.adm   == [true, true, true, false, false, false, false, false]
    # the three one-rung nodes between 45.84 and 91.68 decide nothing
    @test st.indet == [false, false, false, true, true, true, false, false]
    # 119.416 and 4953.122 are above 2x threshold: the gate's own REJECTED-FAR
    # level, so a short price there is still a rejection
    @test !st.indet[7] && !st.indet[8]
    # adm and indet never both hold
    @test !any(st.adm .& st.indet)
end

@testset "a full-ladder node is never indeterminate" begin
    chi2   = [56.120, 67.550, 81.734]      # 3S's low end, all four rungs
    nrungs = [     4,      4,      4]
    st = classify_nodes(chi2, nrungs, TABS)
    @test !any(st.short)
    @test !any(st.indet)
    @test !any(st.adm)                     # rejected, and decided
end

@testset "ladder_worth is the largest drop on the full-ladder nodes" begin
    # 3S: smoothest rung and best, for the nodes that have all four
    best      = [81.734, 80.492, 78.285, 74.384, 67.550, 56.120, 39.475, 26.016, 27.379]
    smoothest = [102.967, 100.863, 97.759, 92.891, 84.895, 71.862, 52.493, 31.870, 30.425]
    nrungs    = fill(4, length(best))
    @test ladder_worth(best, nrungs, smoothest) ≈ 21.233 atol = 1e-3
    # a short-priced node contributes nothing, whatever its drop
    push!(best, 50.816); push!(smoothest, 50.816); push!(nrungs, 1)
    @test ladder_worth(best, nrungs, smoothest) ≈ 21.233 atol = 1e-3
end

@testset "the measured drops exceed ladder_worth near the edge" begin
    # WHY THE RULE DOES NOT EXTRAPOLATE. 2Sv2's largest full-ladder drop is
    # 16.23, but re-pricing its one-rung node at 6.4 S gave
    # 79.2081 -> 52.0691 -> 46.5086 -> 46.0958: a drop of 33.11, twice the
    # column maximum. An extrapolated rule would have called it rejected.
    @test 79.2081 - 46.0958 > 16.23
    # and it would have been wrong about the direction that matters: the node
    # ends 0.26 ABOVE the threshold, not 33.4 above it
    @test 46.0958 > TABS
    @test 46.0958 - TABS < 0.3
    # 3S's node, by contrast, crosses: a verdict flip, not a margin change
    @test 50.8163 > TABS
    @test 36.7321 < TABS
end

@testset "degenerate inputs" begin
    @test classify_nodes(Float64[], Int[], TABS).nfull == 0
    @test_throws ArgumentError classify_nodes([1.0, 2.0], [4], TABS)
    # a NaN chi2 is neither admissible nor indeterminate
    st = classify_nodes([NaN, 40.0], [1, 4], TABS)
    @test st.adm == [false, true]
    @test st.indet == [false, false]
end
