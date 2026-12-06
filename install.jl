#!/usr/bin/env julia
# install.jl -- set the environment up, working around an upstream packaging bug.
#
#   julia --project=. install.jl
#
# WHY THIS SCRIPT EXISTS. `Pkg.instantiate()` on its own does not work from a
# clean Julia depot, and the error it gives points at this repository rather
# than at the cause. The chain is:
#
#   HiQGA's deps/build.jl runs Conda.add("matplotlib") unconditionally, and
#   then overwrites ENV["PYTHON"] with its own conda python -- so setting
#   PYTHON yourself does nothing.
#   conda writes its launcher's shebang one of two ways, and the choice is made
#   by PATH LENGTH, not by the operating system: if `#!<abs path to conda's own
#   python>` would exceed conda's 127-character limit it writes
#   `#!/usr/bin/env python` instead, and `env` then resolves `python` through
#   PATH. Measured boundary, same machine and Manifest either side: a depot
#   python path of 125 characters gets the absolute shebang and works with NO
#   python on PATH at all; 126 and above gets `env python` and fails.
#   A short depot -- ~/.julia is about 57 characters -- therefore never hits
#   this, which is why GitHub's runners install cleanly and a deep project-local
#   or scratch depot does not.
#   => conda exits 127 before it does anything, the HiQGA build fails, and
#      instantiate takes the whole environment down with it.
#
#   AND A SYSTEM `python` DOES NOT FIX IT. With `env python` resolving to
#   /usr/bin/python3, conda fails differently: ModuleNotFoundError: No module
#   named 'conda'. Only CONDA'S OWN python can run conda. So what step 3 does
#   is not "supply a python" -- it is "put conda's python where env will find
#   it". An earlier version of this comment blamed Debian and Ubuntu having no
#   system python; that was a wrong explanation of a real failure, and an
#   independent review measured the actual cause.
#
# PUTTING CONDA'S BIN ON PATH IS THE FIX. An earlier version of this file
# credited the alias it creates in step 2; that was wrong. On Miniconda 26.9.4
# the installer already ships the alias and step 2 reports "already present",
# yet the build still fails without the PATH change. The alias step is kept as
# a fallback for older Miniconda that may genuinely have lacked it.
# Verified from an empty depot.
# STEP 0: refuse anything but the 1.12 series. [compat] julia does NOT enforce
# this -- Pkg prints a warning for the active project and carries on, which a
# review proved by installing on 1.11.7 and crashing deep inside
# PrecompileTools with an UndefVarError for Base.StaticData. The pinned
# Manifest resolves PrecompileTools 1.3.4, whose src/invalidations.jl wants
# Base.ReinferUtils or Base.StaticData, and neither exists before 1.12. So the
# check has to be here, where it can actually stop.
#
# IT IS A RANGE, NOT A FLOOR, since 12 Nov 2026. The check read
# `VERSION < v"1.12"` and the message said "1.12 or newer", so 1.13 passed it
# and the install failed later, somewhere with no mention of the version. This
# is the same shape as the defects this project keeps finding: a stated
# requirement that does not match what is enforced.
#
# EVIDENCE STATUS, so nobody takes this as measured when it is not:
#   MEASURED here  the Manifest declares julia_version = "1.12.6" and pins
#                  stdlib versions from that series (LinearAlgebra 1.12.0,
#                  Printf/Random/Statistics 1.11.0), and the old gate accepted
#                  1.13 -- both checked on this tree
#   REPORTED       the maintainer hit a failed setup on 1.13 on 12 Nov 2026
#   NOT RECORDED   the 1.13 error text. It was not reproduced here: only 1.12.6
#                  is installed on the machine where this was written. If you
#                  hit it, paste the error into this block.
if VERSION < v"1.12"
    println("""
    ERROR: this project needs Julia 1.12.x; you are on $VERSION, which is older.

      Why: the pinned Manifest.toml resolves PrecompileTools 1.3.4, which
      needs Base.ReinferUtils or Base.StaticData. Neither exists before
      1.12, so the install fails inside PrecompileTools rather than here.

      Get 1.12 with juliaup:  juliaup add 1.12 && juliaup default 1.12
      or from https://julialang.org/downloads/
    """)
    exit(1)
elseif VERSION >= v"1.13"
    println("""
    ERROR: this project needs Julia 1.12.x; you are on $VERSION, which is newer.

      Why: Manifest.toml is machine-generated, was resolved on 1.12.6, and
      declares julia_version = "1.12.6" along with stdlib versions from that
      series. Setup is reported to fail on 1.13.

      Re-resolving the Manifest on 1.13 would get past this, but it would
      also change the dependency set the published numbers were produced
      with, so it is not something to do casually: SMRPInversion is pinned to
      a branch and the AEM results depend on it.

      Get 1.12 with juliaup:  juliaup add 1.12 && juliaup default 1.12
      or from https://julialang.org/downloads/
    """)
    exit(1)
end

using Pkg

@info "step 1/4  installing packages (the HiQGA build step is expected to fail here)"
# The catch used to be bare, so NOTHING about the cause reached the log and a
# reviewer found the real CI log contained zero occurrences of "rror". The
# README said "a red `Error building HiQGA` scrolling past is the normal path";
# on these depots it does not scroll past, because this swallowed it.
const STEP1 = Ref{Union{Nothing,Exception}}(nothing)
# PYTHON="" BEFORE ANYTHING BUILDS. PyCall's build picks up whatever `python3`
# is on PATH; on a bare Debian (5 Dec 2026) that was the system 3.11 with no
# development library, and the build died with "Couldn't find libpython" BEFORE
# HiQGA's build -- the one this script expects to fail -- ever ran. An empty
# PYTHON makes PyCall use Conda's python, which is the python HiQGA's build
# installs and uses anyway, so there is one python rather than two. CI never
# saw the failure because its runners ship libpython3-dev.
ENV["PYTHON"] = ""
try
    Pkg.instantiate()
    @info "instantiate completed with no workaround needed"
catch e
    STEP1[] = e
    @info "instantiate stopped at a build step, as expected -- continuing"
    # The LAST lines, not the first. A reviewer showed the first twelve are the
    # Miniconda installer's own chatter ("Unpacking payload...", ten Extracting
    # lines) and that the cause -- /usr/bin/env: 'python': No such file or
    # directory -- never appeared in the real CI log at all. It is near the end.
    let ls = filter(!isempty, strip.(split(sprint(showerror, e), "\n")))
        println("    | ... ", max(length(ls) - 14, 0), " earlier lines omitted")
        for l in ls[max(end - 13, 1):end]
            println("    | ", l)
        end
    end
end

# A FAILED FIRST ATTEMPT IS NOT RETRIED BY instantiate(). It skips a build it
# has already tried, so a second run went straight to "PyCall not properly
# installed. Please run Pkg.build("PyCall")" and stopped at step 2 exactly as
# the first had. Do what that message says, here, so one command is enough on
# the second run as well as the first.
# TOLERANT, like step 1. Under a long depot path conda writes its launcher with
# `#!/usr/bin/env python` and no `python` exists yet, so this build fails too --
# and when it was a bare call it took the whole script down BEFORE step 2, the
# step that creates the alias to fix exactly that. CI's "long depot path" job
# caught it on 5 Dec 2026 (the first run after this step was added). The build
# is retried in step 3, with conda's bin on PATH.
let ok = try; @eval using PyCall; true; catch; false; end
    if !ok
        @info "step 1b/4  PyCall did not load; building it on Conda's python (a failed earlier build is not retried by instantiate)"
        try
            Pkg.build("PyCall")
        catch e
            @info "  PyCall's build failed here; retried in step 3 once conda's bin is on PATH"
            let ls = filter(!isempty, strip.(split(sprint(showerror, e), "\n")))
                for l in ls[max(end - 5, 1):end]; println("    | ", l); end
            end
        end
    end
end

@info "step 2/4  checking conda's python alias (a fallback; the PATH in step 3 is the fix)"
# Conda is a DIRECT dependency of this project purely so this line works: it is
# a transitive dependency of HiQGA, and `using Conda` failed here when it was
# only transitive.
using Conda
bin = joinpath(Conda.ROOTENV, "bin")
# "rerun and read the log" pointed at a log with nothing in it, because step 1's
# bare catch had eaten the reason. The commonest cause is a SPACE in the depot
# path: Conda.jl refuses outright on any platform (`' ' in PREFIX`), so conda
# never gets as far as bootstrapping. A reviewer hit this and could not tell
# what to do.
if !isdir(bin)
    why = STEP1[] === nothing ? "" :
          "\n\n  step 1 failed with:\n    " *
          replace(first(split(sprint(showerror, STEP1[]), "\n"), 3) |> x -> join(x, "\n    "), "\r" => "")
    hint = occursin(" ", Conda.ROOTENV) ?
        "\n\n  THE DEPOT PATH CONTAINS A SPACE:\n    $(Conda.ROOTENV)\n" *
        "  Conda.jl refuses to bootstrap into a path with a space (its own\n" *
        "  message says Windows; on Linux it fires too).\n\n" *
        "  THE FIX: use a depot path without spaces. That is one step.\n\n" *
        "  Setting CONDA_JL_HOME is NOT one step, and a reviewer measured it:\n" *
        "  Conda.jl caches the spaced path in its deps.jl, so you need\n" *
        "    CONDA_JL_HOME=<path> julia --project=. -e \'using Pkg; Pkg.build(\"Conda\")\'\n" *
        "    CONDA_JL_HOME=<path> julia --project=. -e \'using Pkg; Pkg.build(\"HiQGA\")\'\n" *
        "  and only then does install.jl finish. Re-running install.jl alone\n" *
        "  fails again with this same message." : ""
    error("conda was never bootstrapped at $bin" * hint * why)
end
if isfile(joinpath(bin, "python")) || islink(joinpath(bin, "python"))
    @info "  alias already present"
else
    cand = filter(f -> occursin(r"^python3\.\d+$", f), readdir(bin))
    isempty(cand) && error("no python3.x found in $bin")
    symlink(first(cand), joinpath(bin, "python"))
    @info "  created python -> $(first(cand))"
end

@info "step 3/4  building HiQGA with conda's bin on PATH"
ENV["PATH"] = bin * ":" * ENV["PATH"]
# PyCall first if it still does not load: with conda's bin on PATH the
# env-python shebang now resolves to the alias step 2 made.
let ok = try; @eval using PyCall; true; catch; false; end
    if !ok
        @info "  rebuilding PyCall with conda's bin on PATH"
        Pkg.build("PyCall")
    end
end
Pkg.build("HiQGA")

@info "step 4/4  finishing and loading everything"
Pkg.instantiate()
using HiQGA, SMRPInversion, SNMRForward, JLD2
@info "environment ready. next:  julia --project=. test/runtests.jl"
