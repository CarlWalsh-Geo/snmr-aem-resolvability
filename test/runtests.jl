# runtests.jl -- the checks that do not need a finished inversion.
#
#   julia --project=. test/runtests.jl
#
# Each of these guards a bug that actually happened in this project:
#   config              inheritance, and every validation rule firing
#   noise seed          rseed reaching makenoisydata!, which once silently did not
#   synthetics/         the truth generator's own suite, included from here
#   stage0 roundtrip    the sealed artefact rebuilding the operator exactly
#   gate solver         the conductance constraint being met at the optimum
#   stage3 integral     the window integral against a direct sum
# Each names the files it needs and skips, loudly, when they are absent.
using Test, Printf
const ROOT = normpath(joinpath(@__DIR__, ".."))

# The field workflow's control-file reader, loaded at TOP LEVEL: `using` is a
# top-level-only expression, and putting it inside the @testset made the whole
# block contribute zero tests without erroring -- which is exactly the kind of
# silent pass this suite exists to prevent, and it nearly shipped.
# Absolute, and captured here: synthetics/test/runtests.jl defines its OWN ROOT
# (as synthetics/), which clobbers this one, so a later joinpath(ROOT, ...)
# resolved to synthetics/fieldrun/... and the include failed.
include(joinpath(@__DIR__, "truthpath.jl"))
const FIELDRUN_DIR = joinpath(ROOT, "fieldrun")
const FIELDCONFIG_TEST = let f = joinpath(FIELDRUN_DIR, "test", "test_fieldconfig.jl")
    isfile(f) ? f : ""
end
const UDFSYSTEM_TEST = let f = joinpath(FIELDRUN_DIR, "test", "test_udf_system.jl")
    isfile(f) ? f : ""
end
# THE FIELD INPUT SET IS NOT IN THIS REPOSITORY, so these two cannot run from a
# clone alone. udf_system.jl parses the SkyTEM .des at load time and
# cross-checks it there, which is the point of the test, and the .des is survey
# data. [paths] in the shipped control file is ${FIELD_DATA}/..., so without
# that variable load_config errors by design. Skip loudly -- the suite's rule
# is that a test names what it needs and says when it is absent, never passes
# vacuously.
const HAVE_FIELD_DATA = let d = get(ENV, "FIELD_DATA", "")
    d != "" && isdir(d) && isfile(joinpath(d, "sites.csv"))
end
if FIELDCONFIG_TEST != "" && !HAVE_FIELD_DATA
    @info string("SKIPPED test_fieldconfig and test_udf_system: ",
                 haskey(ENV, "FIELD_DATA") ?
                   "FIELD_DATA=$(ENV["FIELD_DATA"]) has no sites.csv" :
                   "FIELD_DATA is not set",
                 ". The field input set is not held in this repository; see ",
                 "fieldrun/example/README.md.")
end
if FIELDCONFIG_TEST != "" && HAVE_FIELD_DATA
    include(joinpath(FIELDRUN_DIR, "common", "fieldconfig.jl"))
    using .FieldConfig
    # udf_system.jl parses the .des at load time and now cross-checks it there,
    # so loading it IS the test of the cross-check; the testset then asserts the
    # parsed values. Top level, because `using` is top-level only -- a lesson
    # from wiring the fieldconfig test inside a @testset and getting zero tests
    # with no error.
    FieldConfig.load_config(joinpath(FIELDRUN_DIR, "config", "udf_example.toml"))
    include(joinpath(FIELDRUN_DIR, "stages", "udf_system.jl"))
    using .UDFSystem
end

@testset "snmr-aem-resolvability" begin
    @testset "config inheritance and validation" begin
        include(joinpath(ROOT, "src", "config.jl"))
        for f in readdir(joinpath(ROOT, "configs"); join = true)
            endswith(f, ".toml") || continue
            c = SiteConfig.resolve(f)
            i = SiteConfig.assertvalid(c; root = ROOT, require_files = false)
            @test i.m_prior[1] < i.m_prior[2]
            @test i.role in ("primary", "saline_control")
            # a control without its parent named has produced one retracted
            # finding in this project; the validator must refuse it
            i.role == "saline_control" && @test !isempty(i.parent)
        end
    end

    @testset "noise seed reaches makenoisydata!" begin
        # The seed test is behavioural now, so it needs the operator builders.
        # These includes are what the integration tests use too.
        include(joinpath(ROOT, "src", "aem_setup.jl"))
        include(joinpath(ROOT, "src", "aem_jac.jl"))
        include(joinpath(@__DIR__, "test_noise_seed.jl"))
    end

    # Stage 0 on a committed config. Nothing ran Stage 0 -- not CI, not this
    # suite -- which is how a seal that threw KeyError on every committed config
    # shipped and killed every real run for a round.
    @testset "Stage 0 seal on a committed config" begin
        include(joinpath(@__DIR__, "test_stage0_seed.jl"))
    end

    # The truth generator's own suite, from the repository it used to be.
    # Running it from here is the point of consolidating: one install, one
    # command, and the generator can no longer drift from the stages that
    # consume its output.
    include(joinpath(ROOT, "synthetics", "test", "runtests.jl"))

    # The field workflow's control-file reader. Its README claimed its failure
    # paths were "each negative-tested" while nothing was committed; this is
    # that claim made true. No stage outputs or field data needed.
    # Both need the field input set, which this repository does not hold; the
    # loud skip is printed above, where HAVE_FIELD_DATA is decided.
    (FIELDCONFIG_TEST == "" || !HAVE_FIELD_DATA) ||
        @testset "fieldrun control file" begin include(FIELDCONFIG_TEST) end
    (UDFSYSTEM_TEST == "" || !HAVE_FIELD_DATA) ||
        @testset "fieldrun SkyTEM system" begin include(UDFSYSTEM_TEST) end

    # The T=1 slot in iteration order, which the replicate mixing gate is
    # computed on. Pure function; no outputs needed.
    @testset "fieldrun T=1 slot order" begin
        isdefined(@__MODULE__, :PrerunLib) ||
            Base.include(@__MODULE__, joinpath(FIELDRUN_DIR, "common", "prerun_lib.jl"))
        # 3 chains, 2 at T=1, saved at 6 steps; burn-in 0.5 starts at step 3
        T = [[1.0, 1.0, 2.0, 1.0, 1.0, 2.0],
             [1.0, 2.0, 1.0, 1.0, 2.0, 1.0],
             [2.0, 1.0, 1.0, 2.0, 1.0, 1.0]]
        o = PrerunLib.t1_slot_order(T; burninfrac = 0.5)
        @test o == [(3, 2, 2), (3, 3, 2), (4, 1, 3), (4, 2, 3),
                    (5, 1, 4), (5, 3, 3), (6, 2, 4), (6, 3, 4)]
        # two draws per step, every step from the burn-in start
        @test length(o) == 2 * (6 - 3 + 1)
        @test issorted(first.(o))
    end

    # s integrated out of the SNMR likelihood. Pure maths on the quadrature;
    # no forward model needed.
    @testset "fieldrun marginal s" begin
        isdefined(@__MODULE__, :SMRMarginal) ||
            Base.include(@__MODULE__, joinpath(FIELDRUN_DIR, "common", "smr_marginal.jl"))
        M = SMRMarginal
        N = 22
        # flat prior on log s, wide bounds: the Jeffreys marginal is analytic,
        # -log[Gamma(N/2) (2/R)^(N/2)], and Gamma(11) = 10!
        J = M.MarginalQuad(N, 0.0, Inf, (log(1e-8), log(1e10)))
        for R in (3.0, 22.0, 300.0, 1e4)
            @test M.marginal_U(J, R) ≈ -log(factorial(10)) + (N / 2) * log(R / 2) atol = 1e-6
            # E[log s | R] for s ~ InvGamma(N/2, R/2): log(R/2) - digamma(11)
            @test M.mean_log_s(J, R) ≈ log(R / 2) - 2.3517525890667211 atol = 1e-5
        end
        # the stored misfit inverts back to R
        Q = M.MarginalQuad(N, 0.0, 2.0, (log(1e-2), log(1e4)))
        for R in (0.5, 10.0, 22.0, 1e3, 1e5)
            @test M.rss_from_U(Q, M.marginal_U(Q, R)) ≈ R rtol = 1e-8
        end
        # against a much finer direct integral of the hierarchical U, with the
        # log-normal prior and the bounds
        Uh(R, u) = 0.5 * (R * exp(-u) + N * u + u^2 / 2.0^2)
        uu = range(log(1e-2), log(1e4), length = 200_001); hu = step(uu)
        for R in (5.0, 22.0, 2e3)
            v = [-Uh(R, u) for u in uu]; m = maximum(v)
            direct = -(m + log(hu * (sum(exp.(v .- m)) - 0.5 * (exp(v[1] - m) + exp(v[end] - m)))))
            @test M.marginal_U(Q, R) ≈ direct atol = 1e-5
        end
        # posterior draws of s: E[1/s | R] = N / R in the Jeffreys case
        rng = M.MersenneTwister(7)
        d = M.draw_log_s(J, fill(50.0, 40_000), rng)
        @test sum(exp.(-d)) / length(d) ≈ N / 50.0 rtol = 0.02
        @test all(isfinite, d)
    end

    # Each integration test names the FILES it needs, not a directory. The gate
    # used to be `isdir(ROOT/outputs)`, which is not what any of them read: as
    # soon as a pipeline run created outputs/, two of them fired and died on a
    # missing data/truth_murray3.jld2. Two guard themselves internally and two
    # do not, and the directory check hid the difference.
    for (name, script, needs) in (
            ("Stage 0 roundtrip", "test_stage0_roundtrip.jl", String[]),
            # gate solver and conductance constraint are NOT here: they end with
            # exit(), so `include`ing them kills this process. See SUBPROCESS
            # below.
            ("Stage 3 integral",  "test_stage3_integral.jl",  String[]),
            # Brought across 1 Dec 2026. Each guards a convention that is
            # easy to get wrong and silent when you do; the window one is
            # the sharpest -- src/window.jl's header records that reading
            # zsmr as 60 cell BOUNDARIES instead of 60 layer BOTTOMS gives
            # 0.2786 on 3P where the answer is 0.2811, "small enough to look
            # like a run-to-run difference and large enough to move a
            # ceiling".
            ("window convention", "test_window_convention.jl", String[]),
            ("stage scripts load", "test_stage_loads.jl",      String[]),
            ("run folders",       "test_run_folders.jl",       String[]),
            ("refinement merge",  "test_refine_merge.jl",      String[]),
            ("stage 2 pooling",   "test_stage2_pool.jl",       String[]),
            ("stage 2 run folder","test_stage2_rundir.jl",     String[]),
            ("soft-scope lint",   "test_soft_scope.jl",        String[]),
            ("aem retain_draws",  "test_retain_draws.jl",
             ["fieldrun/common/fieldconfig.jl"]),
            # The agreement test at fixed lambda^2: what justifies keeping two
            # solvers. Needs a Stage 0 artefact, which truthpath.jl resolves;
            # the test skips loudly and names where it looked.
            ("two solvers",       "test_two_solvers.jl",      String[]),
            # Arrived with gate_check 1 Dec 2026.
            # edge finder is NOT here: it has no @test macros at all -- it
            # prints its own ok/FAIL and exit(1)s on failure -- so included it
            # contributes ZERO assertions on a pass and kills this process on a
            # fail. Run as a subprocess below, like the other exit() scripts.
            ("gate acceptance",   "test_gate_acceptance.jl",  String[]),
            # Added 1 Dec 2026 with the --config guard. Spawns two short
            # julia processes; both exit during argument handling, so it
            # needs no ensembles and no truth.
            ("report config guard", "test_report_config.jl",  String[]),
            # Added 6 Dec 2026 after seven tracked files were found carrying the
            # maintainer's home path, one of them a binary fixture. git grep, so
            # fixtures are checked too. Needs no artefacts.
            ("no local paths",    "test_no_local_paths.jl",   String[]),
            # Added 1 Dec 2026. Pure function, real fixtures from the gate of
            # record and from re-pricing its two one-rung nodes; no artefacts.
            ("gate node states",  "test_gate_states.jl",     String[]))
        f = joinpath(@__DIR__, script)
        # A bare *.jld2 name goes through the resolver; anything with a
        # separator is a literal path relative to the repository root.
        resolve(n) = (occursin('/', n) || occursin('\\', n)) ?
                     (isfile(joinpath(ROOT, n)) ? joinpath(ROOT, n) : "") :
                     truth_path(n)
        missing_inputs = [n for n in needs if isempty(resolve(n))]
        if !isfile(f)
            @printf("  SKIPPED %-26s script not present\n", name)
        elseif !isempty(missing_inputs)
            @printf("  SKIPPED %-26s needs %s\n", name, join(missing_inputs, ", "))
        else
            @testset "$name" begin; include(f); end
        end
    end

    # ---- SUBPROCESS, because these two END WITH exit() -------------------
    #
    # test_gate_solver.jl and test_cond_constraint.jl are standalone scripts
    # that finish with `exit(all(...) ? 0 : 1)`. Included here, a PASS calls
    # exit(0) and takes this whole process with it: the suite stops at that
    # point, reports success, and every test registered after it never runs.
    # That is precisely "exit code 0 is not evidence" -- and it is how they
    # behaved for one run after their inputs were made resolvable, truncating
    # the suite at 24 checks with no Test Summary printed at all.
    #
    # They are not rewritten, because exiting with a status is correct for a
    # script meant to be run directly and documented that way. They are run as
    # what they are, and the exit status is the assertion.
    #
    # OPT-IN, because they are slow. MEASURED, not estimated: the gate solver
    # loops four columns (3, 2, 3S, 2S) through full Occam solves and took
    # 37 min 56 s wall on this machine, 24 of 24 checks passed, against the
    # 97 seconds the rest of this suite takes. That is a 24x multiplier on the
    # whole run for 24 assertions, which does not belong in a default suite.
    # RUN_SLOW_TESTS=1 turns them on.
    @testset "standalone solver scripts" begin
        slow = get(ENV, "RUN_SLOW_TESTS", "") in ("1", "true", "yes")
        # (name, script, needed truth or "", is_slow). The flag is PER ENTRY:
        # the gate solver takes 38 minutes against real data, but the edge
        # finder drives a MOCK solver and finishes in seconds, so gating it
        # behind RUN_SLOW_TESTS would hide a fast check for no reason.
        for (name, script, need, isslow) in
                (("gate solver",            "test_gate_solver.jl",    "truth_murray3.jld2", true),
                 ("conductance constraint", "test_cond_constraint.jl", "truth_murray3.jld2", true),
                 ("edge finder",            "test_edgefinder.jl",      "",                   false))
            f = joinpath(@__DIR__, script)
            if !isfile(f)
                @printf("  SKIPPED %-26s script not present\n", name)
            elseif !isempty(need) && isempty(truth_path(need))
                @printf("  SKIPPED %-26s needs %s; looked in:\n", name, need)
                for c in truth_searched(need); @printf("      %s\n", c); end
            elseif isslow && !slow
                @printf("  SKIPPED %-26s slow (38 min measured); RUN_SLOW_TESTS=1 to run\n", name)
            else
                @printf("  running %-26s as a subprocess (it calls exit())\n", name); flush(stdout)
                t0 = time()
                ok = success(run(ignorestatus(`$(Base.julia_cmd()) --project=$(ROOT) $f`)))
                @printf("  %-26s %s in %.0f s\n", name, ok ? "PASSED" : "FAILED", time() - t0)
                @test ok
            end
        end
    end
end
