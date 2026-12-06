# test_report_config.jl -- a field report page cannot default its petrophysics
# to a synthetic column.
#
# tools/make_report.jl reads the porosity range, the cementation exponent,
# mg/L per S/m and the clay ceiling from --config, and --config defaulted to
# configs/synth_3P.toml. --notruth, which says "this is a field site", did not
# override that. So the Mulan32 and UD42 pages were built quoting Murray Basin
# petrophysics; the salinity the page shows is
# (sigma_bulk - clay) / theta^m * mg_per_sm, so three of its four terms were
# from the wrong basin, and nothing on the page said so.
#
# Two assertions, run as subprocesses because the guard is an error() at load
# time and the script is not a module:
#
#   --notruth without --config must REFUSE, and the message must name --config
#   --notruth WITH --config must get past that guard
#
# The second matters as much as the first: a guard that fires on the legitimate
# case is worse than no guard, and "it errors" alone cannot tell the two apart.
# So the second asserts the failure is NOT this one -- it still fails, on the
# missing ensembles, which is the right place for it to fail.
#
# A third assertion was added when --col turned out to have the same shape of
# problem: it selects the gate shards and NOTHING else, so --col 2Sv2 with no
# other flags built a page from the 3P ensembles, the 3P truth, the 3P
# petrophysics and the 3P window and exited 0. Those were the commands in
# tools/README_report.md.
#
# Cheap: all of these exit during argument handling, before any data is read.

using Test

const MR = joinpath(ROOT, "tools", "make_report.jl")

if !isfile(MR)
    @info "SKIPPED: tools/make_report.jl not present"
else
    # the geometry check comes FIRST in the script, so these three have to be
    # present or the run stops before reaching the config guard and the test
    # would pass for the wrong reason
    geom = ["--notruth", "--loopside", "100.0", "--incdeg", "-50.0",
            "--bet", "5.0e-5", "--out",
            joinpath(mktempdir(), "unwritten.html")]

    function run_report(extra)
        out = IOBuffer()
        cmd = Cmd(`$(Base.julia_cmd()) --project=$ROOT $MR $geom $extra`;
                  dir = ROOT, ignorestatus = true)
        p = run(pipeline(cmd; stdout = out, stderr = out))
        (p.exitcode, String(take!(out)))
    end

    @testset "field page refuses a defaulted petrophysics config" begin
        code, txt = run_report(String[])
        @test code != 0
        @test occursin("--config", txt)
        # the message has to say WHY, not just name a missing flag
        @test occursin("synth", txt)
        # and it must not have got as far as writing anything
        @test !occursin("standalone document", txt)
    end

    @testset "an explicitly named config gets past the guard" begin
        cfg = joinpath(ROOT, "configs", "synth_3P.toml")
        if !isfile(cfg)
            @info "SKIPPED: configs/synth_3P.toml not present"
        else
            code, txt = run_report(["--config", cfg])
            # it still fails -- there are no AEM ensembles in a clone -- but
            # NOT on the config guard
            @test !occursin("needs --config", txt)
            # and it failed LATER: it got past argument handling and into the
            # data. Asserting "Petrophysics from" here would be wrong -- the
            # AEM pooling at line ~162 runs long before the petrophysics block
            # at ~1050, so that line is never printed without ensembles, on
            # either version of the script.
            @test occursin("AEM ensemble", txt)
        end
    end

    @testset "a named column with 3P defaults is refused" begin
        out = IOBuffer()
        # no --notruth here: this is the synthetic path
        cmd = Cmd(`$(Base.julia_cmd()) --project=$ROOT $MR --col 2Sv2
                   --name "Test two, brackish" --force --out
                   $(joinpath(mktempdir(), "unwritten.html"))`;
                  dir = ROOT, ignorestatus = true)
        p = run(pipeline(cmd; stdout = out, stderr = out))
        txt = String(take!(out))
        @test p.exitcode != 0
        @test occursin("3P defaults", txt)
        # it must NAME the flags, not just object
        for f in ("--aem", "--truth", "--config", "--smrdata")
            @test occursin(f, txt)
        end
        @test !occursin("standalone document", txt)
    end

    @testset "a name that claims the wrong test number is refused" begin
        # docs/columns.md: 3* is TEST ONE, 2* is TEST TWO, and 3S/2S are the
        # SALINE CONTROLS of 3P/2P -- so 3S is test ONE's control. The labels
        # have been swapped three times: 13 Oct 2026 across the figures and
        # notes, 1 Dec in README_report.md's command block, and 2 Dec in the
        # pages built from it. The title used to be a free string.
        full = ["--aem","a","--snmr","b","--truth","c","--config","d",
                "--smrdata","e","--sens","f","--gatedir","g",
                "--top","7.5","--base","23.5"]
        function run_named(col, name)
            out = IOBuffer()
            cmd = Cmd(`$(Base.julia_cmd()) --project=$ROOT $MR --col $col
                       --name $name --force $full --out
                       $(joinpath(mktempdir(), "unwritten.html"))`;
                      dir = ROOT, ignorestatus = true)
            run(pipeline(cmd; stdout = out, stderr = out))
            String(take!(out))
        end

        txt = run_named("3S", "Test two")
        @test occursin("claims test 2 for a test-1 column", txt)
        # it must quote the convention, not just object
        @test occursin("docs/columns.md", txt)
        @test occursin("SALINE CONTROL", txt)
        @test !occursin("standalone document", txt)

        # the name the committed page of record carries must pass
        ok = run_named("3S", "Test one saline control (3S), uniform-window gate")
        @test !occursin("claims test", ok)
        # and a 2* column claiming test one is refused the other way round
        rev = run_named("2Pv2", "Test one, brackish")
        @test occursin("claims test 1 for a test-2 column", rev)
    end

    @testset "an explicit flag is never objected to" begin
        # --gatedir supersedes --gate and --smooth, so naming the other eight
        # is enough to satisfy the guard. It still fails -- the inputs named
        # here do not exist in a clone -- but NOT on the column check.
        out = IOBuffer()
        cmd = Cmd(`$(Base.julia_cmd()) --project=$ROOT $MR --col 2Sv2
                   --name x --force --aem a --snmr b --truth c --config d
                   --smrdata e --sens f --gatedir g --top 17.5 --base 33.5
                   --out $(joinpath(mktempdir(), "unwritten.html"))`;
                  dir = ROOT, ignorestatus = true)
        p = run(pipeline(cmd; stdout = out, stderr = out))
        txt = String(take!(out))
        @test !occursin("3P defaults", txt)
    end
end
