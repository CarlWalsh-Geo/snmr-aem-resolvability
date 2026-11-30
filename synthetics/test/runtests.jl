# runtests.jl -- the checks that need no install beyond this project.
#
#   julia --project=. test/runtests.jl
#
# These were the generator repository's own tests before the two repositories
# were consolidated. They are run by the suite at the repository root; each
# guards a bug that actually happened:
#
#   config keys     an unknown key being ignored, so a typo changed nothing
#   determinism     the same config giving the same NUMBERS (not the same bytes)
using Test, Printf
# JLD2 at TOP level on purpose: save_column does `@eval Main using JLD2` and
# then invokelatest, which cannot see a binding created in the same world age
# when it is called from inside a @testset. Loading it here means Main.jldsave
# already exists by then.
using JLD2
const ROOT = normpath(joinpath(@__DIR__, ".."))

@testset "snmr-aem-synthetics" begin

    # The noise-seed guard that used to live here is gone, and deliberately.
    # It existed because aem_setup.jl existed TWICE, in this repository and in
    # the workflow one, and the fix landed in only one of them. Consolidation
    # left a single copy at ../src/aem_setup.jl, which test/test_noise_seed.jl
    # at the repository root scans along with every other call site. Two guards
    # over one file is how the first one rotted.

    @testset "config keys" begin
        include(joinpath(ROOT, "src", "SNMRAEMSynthetics.jl"))
        S = SNMRAEMSynthetics

        # every shipped config must load; template.toml claims to show every
        # option, so it is the one most likely to drift from the allow-list
        #
        # RECURSIVE, because readdir is not. config/overnight/ holds five
        # clay*.toml that the flat loop walked straight past: they were shipped
        # 1 Dec 2026 and validated by nothing, which is how a config that no
        # longer loads sits unnoticed until someone runs it. walkdir costs
        # nothing and the count says how many were found.
        nconf = 0
        for (root, _, files) in walkdir(joinpath(ROOT, "config"))
            for name in files
                endswith(name, ".toml") || continue
                nconf += 1
                @test (S.load_config(joinpath(root, name)); true)
            end
        end
        @test nconf >= 10          # 5 at the top level, 5 under overnight/

        write_tmp(body) = (p = tempname() * ".toml"; write(p, body); p)
        base = read(joinpath(ROOT, "config", "minimal.toml"), String)

        # a typo must be refused, not ignored
        @test_throws Exception S.load_config(write_tmp(base *
            "\n[watertable]\ndepth = 8.0\nfring = 0.8\n"))
        @test_throws Exception S.load_config(write_tmp(base *
            "\n[variability]\nlog_sd_phii = 0.1\n"))
        # a key valid elsewhere, in the wrong section
        @test_throws Exception S.load_config(write_tmp(base * "\n[grid]\nphi = 0.3\n"))

        # but a config carrying the forward-model sections must still load:
        # scripts/forward.jl reads [aem] and [smr] off the stored config, and
        # refusing them broke its own inputs
        @test (S.load_config(write_tmp(base *
            "\n[aem]\nnoise_scale = 1.0\nnoise_frac = 0.03\nrseed = 123\n" *
            "[smr]\nloop_side = 88.6\nBe_nT = 58000.0\nnoise_nV = 20.0\n")); true)

        # [unit] instead of [[unit]] parses as one table, and iterating it used
        # to throw MethodError from inside the checker
        @test_throws Exception S.load_config(write_tmp(
            "name = \"t\"\n[unit]\ntop = 0.0\nphi = 0.3\n"))
    end

    @testset "a saved column carries what the stages read" begin
        # tools/smr_data.jl reads zsmr, θ_smrgrid, BE_T, INC_DEG and LOOP_SIDE,
        # and zsmr alone is read by twelve files across stages, tools and
        # figures. A generated column had none of them, so a reviewer got
        # through Stage 1 and died on KeyError: "zsmr" with Stages 2 to 6
        # unreachable. This asserts the contract rather than the symptom.
        include(joinpath(ROOT, "src", "SNMRAEMSynthetics.jl"))
        S = SNMRAEMSynthetics
        include(joinpath(ROOT, "..", "src", "prerun_config.jl"))
        zsmr = PrerunConfig.grid()[3]

        units, cfg = S.load_config(joinpath(ROOT, "config", "confined_aquifer.toml"))
        col = S.build_column(units, cfg)
        a = S.smr_acquisition(col, zsmr)

        for k in (:zsmr, :θ_smrgrid, :σ_smrgrid, :BE_T, :INC_DEG, :LOOP_SIDE, :LARMOR_HZ)
            @test hasproperty(a, k)
        end
        # the SNMR grid must be the inversion's grid, not [smr]'s uniform one:
        # writing the wrong one would not error, it would silently misalign
        # every truth-versus-posterior comparison
        @test a.zsmr == collect(zsmr)
        @test length(a.θ_smrgrid) == length(zsmr)
        @test all(isfinite, a.θ_smrgrid)
        @test all(isfinite, a.σ_smrgrid)
        # acquisition must come from the config, not a silent fallback
        @test a.LOOP_SIDE == 100.0
        @test a.BE_T ≈ 58000.0 * 1e-9
        @test a.INC_DEG == -66.5

        # and it must actually reach the file
        p = tempname() * ".jld2"
        S.save_column(col, p; zsmr = zsmr)
        d = JLD2.load(p)
        for k in ("zsmr", "θ_smrgrid", "BE_T", "INC_DEG", "LOOP_SIDE")
            @test haskey(d, k)
        end
        rm(p, force = true)
    end

    @testset "paper_3P" begin
        include(joinpath(@__DIR__, "test_paper_3P.jl"))
    end

    @testset "determinism, by value" begin
        # By VALUE, not by hash. The .jld2 embeds the Julia version string and a
        # serialised Dict, so its SHA-256 differs between machines and between
        # Julia patch versions while every number is identical -- confirmed on
        # three machines. Comparing hashes would make this test fail for the
        # wrong reason.
        include(joinpath(ROOT, "src", "SNMRAEMSynthetics.jl"))
        S = SNMRAEMSynthetics
        cfg = joinpath(ROOT, "config", "minimal.toml")
        a = S.build_column(S.load_config(cfg)...)
        b = S.build_column(S.load_config(cfg)...)
        for f in (:σ_bulk, :θ_total, :clay, :σw, :S, :φ)
            x, y = getfield(a, f), getfield(b, f)
            @test maximum(abs.(x .- y)) == 0.0
        end
    end

end
