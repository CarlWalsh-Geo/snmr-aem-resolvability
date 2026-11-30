# test_retain_draws.jl -- [aem] retain_draws, which replaced a hardcoded 200.
#
# The bug this guards: `const NDRAWS = 200` in fieldrun/stages/run_aem_transd.jl
# discarded 90% of SMR_UD42's 2,002 assembled draws and 97% of SMR_UD21's
# 6,002, for no stated reason and with nothing in the artefact saying it had
# happened. Two things must hold now:
#
#   1. the key is in the schema, typed and range-checked, so a bad value is
#      refused by name rather than silently coerced;
#   2. the DEFAULT keeps every draw, and the thinning branch is only taken
#      when a positive value is set AND there are more draws than that.
#
# The second is the one that matters. `n >= NDRAWS ? randperm(n)[1:NDRAWS] : ...`
# with NDRAWS = 0 would return an EMPTY index and write a zero-column
# sigma_draws, which every per-draw kernel consumer would then index with
# mod1(ens, 0) and throw on. The expression is reproduced here rather than
# imported because the stage is a script, not a module.

using Test, TOML

@testset "[aem] retain_draws" begin
    cfgdir = joinpath(ROOT, "fieldrun", "common")
    # Whichever field config this branch carries: the key is OPTIONAL with a
    # default of 0, so any config exercises the schema. Named in preference
    # order rather than hardcoded, because the udf42/ and bdu/ configs exist
    # only on the branches that introduced those sites.
    cfgfile = ""
    for c in (joinpath(ROOT, "udf42", "config", "ud42_transd.toml"),
              joinpath(ROOT, "fieldrun", "config", "ud21_night3.toml"),
              joinpath(ROOT, "bdu", "config", "mulan32.toml"),
              joinpath(ROOT, "fieldrun", "config", "udf_example.toml"))
        isfile(c) && (cfgfile = c; break)
    end

    """
    A throwaway input tree satisfying [paths], so this test needs NO FIELD DATA.
    load_config checks that sites/snmr_meta are files, snmr_dir/aem_sounds are
    directories and aem_system*.des exists, and reads a Field_ID column out of
    the site table -- nothing more. Everything here is empty or a header.
    """
    function stub_inputs(sites)
        d = mktempdir()
        mkpath(joinpath(d, "snmr")); mkpath(joinpath(d, "aem", "soundings"))
        mkpath(joinpath(d, "aem", "system"))
        open(io -> println(io, "Field_ID\n" * join(sites, "\n")),
             joinpath(d, "sites.csv"), "w")
        touch(joinpath(d, "snmr_metadata.csv"))
        touch(joinpath(d, "aem", "system", "UDF_AEM_Data.des"))
        d
    end

    if !isfile(joinpath(cfgdir, "fieldconfig.jl")) || isempty(cfgfile)
        @warn "skipping: fieldconfig.jl or any field config absent"
    else
        include(joinpath(cfgdir, "fieldconfig.jl"))
        FC = getfield(Main, :FieldConfig)
        sites = get(TOML.parsefile(cfgfile)["run"], "sites", String[])
        stub = stub_inputs(sites)

        @testset "accepted, and the default keeps everything" begin
            # set or absent, the effective value must be 0 -- keep every draw
            withenv("FIELD_DATA" => stub) do
                c = FC.load_config(cfgfile)
                @test get(c["aem"], "retain_draws", 0) == 0
            end
        end

        @testset "bad values are refused" begin
            base = TOML.parsefile(cfgfile)
            for bad in (-1, -200, 3.5, true, "200")
                base["aem"]["retain_draws"] = bad
                tmp = tempname() * ".toml"
                open(io -> TOML.print(io, base), tmp, "w")
                withenv("FIELD_DATA" => stub) do
                    @test_throws Exception FC.load_config(tmp)
                end
                rm(tmp, force = true)
            end
        end
    end

    @testset "the thinning branch" begin
        # exactly the expression in run_aem_transd.jl
        kept(ND, n) = length((ND > 0 && n > ND) ? collect(1:ND) : collect(1:n))
        @test kept(0, 2002) == 2002      # the default keeps every draw
        @test kept(0, 6002) == 6002
        @test kept(0, 1) == 1            # and does not empty a tiny pool
        @test kept(200, 2002) == 200     # a set cap still thins
        @test kept(200, 200) == 200      # equal: no thinning, no error
        @test kept(200, 150) == 150      # fewer draws than the cap: keep all
        @test kept(5000, 2002) == 2002   # cap above the pool: keep all
    end
end
