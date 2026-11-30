# test_soft_scope.jl -- no script accumulates state in a bare top-level loop.
#
# Julia's soft scope: a variable assigned inside a top-level `for` binds a NEW
# local each iteration. The loop still runs, the accumulator keeps its initial
# value, and Julia only prints a warning. In this project that has silently
# broken a warm-start chain, left a relative threshold at Inf, reported "every
# seed has an upper edge" over a table of "not solved", and thrown
# UndefVarError from the script written to catch start-up failures -- six
# occurrences, every one fixed by moving the loop into a function.
#
# This lint flags the pattern instead of waiting for the seventh. It looks for
# a top-level `for` block that assigns to a name the file also assigns at top
# level, which is exactly the shadowing case that warns. A loop that only
# MUTATES (push!, d[k] = v) is fine and is not flagged.
using Test, Printf

const LINT_DIRS = ("gate_check", "tools", "stages", "src")
# Reviewed and deliberately exempt: nothing yet. Add "path" => "why" here
# rather than loosening the rule.
const EXEMPT = Dict{String,String}()

"Top-level assignment targets: `name = ...` or `name, other = ...` at column 0."
function toplevel_names(lines)
    s = Set{String}()
    for l in lines
        m = match(r"^([A-Za-z_][A-Za-z0-9_!]*)\s*(?:,\s*[A-Za-z_][A-Za-z0-9_!]*\s*)*=(?!=)", l)
        m === nothing && continue
        push!(s, m.captures[1])
        for mm in eachmatch(r"([A-Za-z_][A-Za-z0-9_!]*)\s*(?=,|=)", split(l, "=")[1])
            push!(s, mm.captures[1])
        end
    end
    s
end

function offenders(path)
    lines = readlines(path)
    tl = toplevel_names(lines)
    out = Tuple{Int,String}[]
    # PAREN DEPTH. `lt=lt` inside a multi-line jldsave(...) is a keyword
    # argument, not an assignment, and the first version of this lint flagged
    # two of them in cold_refit.jl. Only a line that starts at paren depth
    # zero can carry a statement.
    depth = 0; pd = 0; blockend = 0
    inloop = Tuple{Int,String}[]        # (line, name) assigned in a top-level loop
    for (i, l) in enumerate(lines)
        code = replace(l, r"#.*$" => "")
        startpd = pd
        pd += count(c -> c in ('(', '[', '{'), code) - count(c -> c in (')', ']', '}'), code)
        if depth == 0 && startswith(l, "for ") && startpd == 0
            depth = 1; continue
        end
        if depth > 0
            if startswith(l, "end")
                depth = 0; blockend = i; continue
            end
            startpd == 0 || continue
            m = match(r"^\s+([A-Za-z_][A-Za-z0-9_!]*)\s*(=(?!=)|[+\-*/]=)", l)
            m === nothing && continue
            n = m.captures[1]
            occursin(Regex("^\\s+(local|global)\\s+" * n), l) && continue
            n in tl && push!(inloop, (i, n))
        end
    end
    # A name assigned in the loop is only a BUG if it is READ after the loop
    # ends. `f` in uniform_check.jl is assigned fresh each iteration and the
    # next top-level occurrence is another assignment, not a read, so it is a
    # per-iteration local and fine. `thr` and `anyfail` were read after their
    # loops, which is precisely why their lost values mattered.
    for (ln, n) in inloop
        # AFTER THE LOOP, not after the assignment. Searching from the
        # assignment found the loop's own next read -- `isfile(f)` one line
        # below -- and flagged every per-iteration local in the file.
        close = findfirst(j -> j > ln && startswith(lines[j], "end"), eachindex(lines))
        close === nothing && continue
        later = findfirst(j -> j > close && occursin(Regex("\\b" * n * "\\b"), lines[j]),
                          eachindex(lines))
        later === nothing && continue
        l = lines[later]
        # an assignment to the same name at column 0 re-binds it; not a read
        occursin(Regex("^" * n * "\\s*(,[^=]*)?=(?!=)"), l) && continue
        push!(out, (ln, n))
    end
    out
end

# ---- the lint must catch the real cases, or it is worth nothing -----------
# Two fixtures reproducing bugs this project actually shipped, and two that
# are legitimate and must NOT be flagged. A lint that passes on everything
# passes on the seventh occurrence too.
let d = mktempdir()
    bad1 = joinpath(d, "bad_accumulate.jl")      # cref = min(cref, ...)
    write(bad1, """
    cref = Inf
    for f in shards
        cref = min(cref, chi(f))
    end
    println(cref)
    """)
    bad2 = joinpath(d, "bad_flag.jl")            # anyfail = true, read after
    write(bad2, """
    anyfail = false
    for col in cols
        anyfail = true
    end
    anyfail && exit(1)
    """)
    ok1 = joinpath(d, "ok_local.jl")             # fresh each iteration
    write(ok1, """
    f = "later"
    for c in cols
        f = path(c)
        isfile(f) || continue
    end
    f = "reassigned at top level"
    println(f)
    """)
    ok2 = joinpath(d, "ok_kwargs.jl")            # keyword args in a call
    write(ok2, """
    lt = 1; targets = 2
    for x in xs
        save(file;
            lt=lt,
            targets=targets)
    end
    println(lt, targets)
    """)
    @test !isempty(offenders(bad1))
    @test !isempty(offenders(bad2))
    @test isempty(offenders(ok1))
    @test isempty(offenders(ok2))
    @printf("  PASS  lint fixtures: flags accumulation and a read-after flag, ignores locals and kwargs\n")
end

files = String[]
for d in LINT_DIRS
    dd = joinpath(ROOT, d)
    isdir(dd) || continue
    for (root, _, fs) in walkdir(dd), f in fs
        endswith(f, ".jl") && push!(files, joinpath(root, f))
    end
end
@printf("  soft-scope lint over %d files in %s\n", length(files), join(LINT_DIRS, ", "))

bad = String[]
for f in files
    rel = relpath(f, ROOT)
    haskey(EXEMPT, rel) && continue
    for (ln, n) in offenders(f)
        push!(bad, "$rel:$ln assigns `$n` in a bare top-level loop; it also exists at top level")
    end
end
if !isempty(bad)
    println("  soft-scope offenders:")
    for m in bad; println("    ", m); end
end
@test isempty(bad)
isempty(bad) && println("  PASS  no accumulator in a bare top-level loop")
