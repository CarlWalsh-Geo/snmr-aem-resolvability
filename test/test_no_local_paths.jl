# No tracked file may carry an absolute local path -- a home directory, a
# session scratch directory, a private data archive. On 6 Dec 2026 seven
# committed places did (a pointer file, a prep script's data roots, two
# gate_check tools, and `config_source` inside a binary fixture, because
# SiteConfig.resolve recorded the config's ABSOLUTE path), and the repository is
# public. `git grep` sees binary fixtures too, which a text-only check misses.
using Test
const ROOT_NLP = normpath(joinpath(@__DIR__, ".."))
@testset "no local paths in tracked files" begin
    # bracketed so the guard's own pattern never matches itself
    pat = raw"/hom[e]/[a-z]|/User[s]/[a-z]|/tmp/claud[e]"
    out = try
        read(Cmd(`git grep -nE $pat -- .`; dir = ROOT_NLP, ignorestatus = true), String)
    catch e
        @warn "git grep unavailable; skipping" e; ""
    end
    hits = filter(!isempty, split(out, "\n"))
    if !isempty(hits)
        println("  absolute local paths in tracked files:")
        for h in hits; println("    ", first(h, 140)); end
    end
    @test isempty(hits)
end
