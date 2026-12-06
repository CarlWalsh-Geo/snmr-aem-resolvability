# make_report.jl -- build the one-page 3P report: AEM ensemble, SNMR ensemble
# and the gate's models on a shared depth axis, with the misfit profile below.
#
#   julia --project=. tools/make_report.jl \
#       --aem   data/aem3P_b1e1,data/aem3P_b1e2,data/aem3P_b1e3,data/aem3P_b1e4 \
#       --snmr  ../synthetics/outputs/HYP_SYNTH/cond_C2_typical3PT.jld2 \
#       --gate  gate_check/results/profile_3P_sed.jld2,gate_check/results/edges_3P_sed2.jld2
#
# Defaults for all three are the sources that exist on this machine today, so
# the bare command reproduces the page. Point --aem at the M4 folders and
# --snmr at the new Stage 2 output when they land and the page is rebuilt with
# one command.
#
# THIS RUNS NO INVERSION AND NO SOLVE. It re-assembles stored chains, bins
# them, reads the gate's stored per-node models, and writes one self-contained
# HTML file. Nothing is written outside --out.
#
# THE HISTOGRAMS ARE BINNED HERE, NOT IN THE BROWSER. Eight thousand AEM draws
# and twenty thousand SNMR draws are not going into a web page; the page gets
# per-cell counts and the percentile lines computed from the full set.
#
# WHY THE PERCENTILES ARE COMPUTED FROM THE POOLED DRAWS AND NOT READ FROM
# aem_posterior.jld2: that file keeps 30 subsampled draws per folder plus its
# own sigma10/50/90, which are per-folder. Pooling four folders changes the
# percentiles, so they are recomputed over the pooled set -- the same quantity
# the histogram shows. `tools/extract_full_draws.jl` is where the assembleTat1
# idiom comes from; stage2_snmr.jl's `pooled_sigma` is the same call.
#
# THE AIR LAYER. `sigma_aem_truth` carries 66 values and the first is the air
# layer the forward model owns (src/aem_setup.jl, and config.toml's note on
# z_max). The truth on the 65-cell grid is therefore `[2:end]`. Getting this
# wrong puts the whole truth profile one cell out of register with the
# ensemble, which looks like a small depth shift rather than an error.
#
# CELLS ON A STATED LIMIT are recomputed from each stored model with the same
# predicate `gate_check/pinned_two_variant.jl:55` uses. The `nbound` field in
# the edge store does not agree with the models it sits beside (it reads 0 at
# C = 0.0506 S where the model has three cells on the floor), so the model is
# taken as the record and the stored field is ignored. The reproduction of
# pinned_two_variant.jl's published counts is asserted below.
using HiQGA, JLD2, Printf, Statistics, Dates
# SparseArrays and LinearAlgebra are for the AEM forward's weighting matrix,
# built the same way uniform_gate.jl builds it.
using SparseArrays, LinearAlgebra
# SNMRForward is needed only to rebuild the kernel the Stage 2 draws were
# inverted with, so the page can print the posterior's own data fit beside the
# kernel-error number it used to print alone.
using SNMRForward
using HiQGA.transD_GP

const HERE = @__DIR__
const ROOT = normpath(joinpath(HERE, ".."))
include(joinpath(ROOT, "src", "aem_setup.jl"))

# ---------------------------------------------------------------- arguments
const ARG = Dict{String,String}()
let i = 1
    while i <= length(ARGS)
        if startswith(ARGS[i], "--") && i < length(ARGS) && !startswith(ARGS[i+1], "--")
            ARG[ARGS[i][3:end]] = ARGS[i+1]; i += 2
        elseif startswith(ARGS[i], "--")
            ARG[ARGS[i][3:end]] = "true"; i += 1
        else
            i += 1
        end
    end
end
arg(k, d) = get(ARG, k, d)
splitlist(s) = [strip(x) for x in split(s, ",") if !isempty(strip(x))]
abspath_rel(p) = isabspath(p) ? p : normpath(joinpath(ROOT, p))

const AEMDIRS = abspath_rel.(splitlist(arg("aem",
    "data/aem3P_b1e1,data/aem3P_b1e2,data/aem3P_b1e3,data/aem3P_b1e4")))
const SNMRF   = abspath_rel(arg("snmr",
    "../synthetics/outputs/HYP_SYNTH/cond_C2_typical3PT.jld2"))
const GATEF   = abspath_rel.(splitlist(arg("gate",
    "gate_check/results/profile_3P_sed.jld2,gate_check/results/edges_3P_sed2.jld2")))
const COLNAME = arg("name", "Test one")
# --col names the column inside a uniform gate run folder: its shards are
# shard_<col>_<k>.jld2 and its edges bisect_<col>.jld2. Only --gatedir uses it.
const COL     = arg("col", "3P")
# EVERY --col-dependent DEFAULT BELOW IS DERIVED FROM COL, not written as 3P.
# Six of them were literal "3P": the truth file, the config, the SNMR data, the
# output name, and the smoothest-model and sensitivity stores. --col selected
# only the gate shards, so four pages "regenerated" for four columns were all
# built from 3P inputs and exited 0. With --stage4 the symptom was quieter: the
# two optional stores were looked for under 3P names while a 2P page was drawn,
# so the toggle was greyed and the depth marker omitted for the wrong reason --
# and had a 3P store existed it would have been drawn on the 2P page.
const TRUTHF  = abspath_rel(arg("truth", "data/truth_murray$(COL).jld2"))

# ---- THE NAME MUST AGREE WITH THE COLUMN -----------------------------------
#
# docs/columns.md owns the convention: a `3*` tag is TEST ONE, the unconfined
# Loxton-Parilla sands; a `2*` tag is TEST TWO, the confined pair. 3S and 2S
# are the SALINE CONTROLS of 3P and 2P -- a control shares its parent's clay,
# porosity and water content bit for bit and differs only in pore-water
# conductivity -- so 3S is test ONE's control, not test two.
#
# The labels have been swapped twice. Once on 13 Oct 2026, across the figures
# and notes. Again on 1 Dec 2026, when tools/README_report.md's command block
# was copied into make_paper_pages.sh: it called 2Pv2 "Test one, brackish" and
# 3S "Test two", and four pages were rebuilt and reported as done under those
# titles. Nothing objected, because the title is a free string.
#
# It is not free any more. The tag's leading digit decides which test number
# the name may claim.
let lc = lowercase(COLNAME)
    saysone = occursin("one", lc) || occursin(" 1", lc)
    saystwo = occursin("two", lc) || occursin(" 2", lc)
    fam = startswith(COL, "3") ? 1 : startswith(COL, "2") ? 2 : 0
    bad = fam == 1 ? saystwo && !saysone :
          fam == 2 ? saysone && !saystwo : false
    bad && error("""
        --col $COL with --name "$COLNAME".

        docs/columns.md: a 3* column is TEST ONE (unconfined Loxton-Parilla
        sands), a 2* column is TEST TWO (the confined pair). 3S and 2S are the
        SALINE CONTROLS of 3P and 2P, so 3S is test ONE's control.

        This name claims test $(fam == 1 ? 2 : 1) for a test-$(fam) column.
        The labels have been swapped twice before; use the name the committed
        page carries, or tools/make_paper_pages.sh, which holds all four.
        """)
end
# --notruth: a FIELD site has no truth. Every truth line, the true window
# conductance and the true water content are then omitted rather than drawn
# empty or, worse, drawn as zero. The three geometry numbers the SNMR kernel
# rebuild takes from the truth file must then be given on the command line,
# because they describe the instrument and not the ground.
const NOTRUTH = haskey(ARG, "notruth")
const LOOPSIDE = parse(Float64, arg("loopside", "NaN"))
const INCDEG   = parse(Float64, arg("incdeg", "NaN"))
const BET      = parse(Float64, arg("bet", "NaN"))
NOTRUTH && !all(isfinite, (LOOPSIDE, INCDEG, BET)) && error("""
    --notruth needs --loopside, --incdeg and --bet: without the truth file
    there is nothing else to build the SNMR kernel geometry from.""")
"""
The window conductance of the truth, as the EXACT integral of sigma over
[a, b) on the truth's own fine grid.

`z` IS CELL CENTRES, not cell tops: on truth_murray2P.jld2 z[1] = 0.125 with
dz = 0.25, so the first cell spans 0.0-0.25 m. Getting this backwards shifts
every cell half a thickness and cost 0.0315 dex (7.5%) on 2P before the
cross-check below caught it.

The previous form, `sum(sb[i]*dz for i if a <= z[i] < b)`, took a whole cell
whenever its centre fell inside the window. That is exact only while the window
edges land on truth cell boundaries -- which they do here, 18.25 and 34.25 both
being multiples of dz -- and silently wrong by up to half a cell at each edge
when they do not. The overlap form below is exact either way and agrees with
the old one, 0.7314 S, on this column.
"""
function truth_window_fine(path, a, b)
    isfile(path) || return NaN
    T = JLD2.load(path); z = Float64.(T["z"]); sb = Float64.(T["σ_bulk"])
    dz = T["dz"]
    dzv = dz isa AbstractArray ? Float64.(dz) : fill(Float64(dz), length(z))
    tot = 0.0
    for i in eachindex(z)
        t = z[i] - dzv[i]/2                    # centre -> top
        ov = min(t + dzv[i], b) - max(t, a)
        ov > 0 && (tot += sb[i] * ov)
    end
    tot
end
const SENSF   = abspath_rel(arg("sens", "gate_check/results/sensdepth_$(COL).jld2"))
# The petrophysics config. The default is a SYNTHETIC column, which is right
# for the four paper columns and wrong for every field site, so --notruth has
# to name one. It was defaulting silently: the Mulan32 and UD42 pages quoted
# Murray Basin porosity, cementation and clay ceilings, and the salinity the
# reader slides to is (sigma_bulk - clay) / theta^m * mg_per_sm, so three of
# the four numbers in that expression came from the wrong basin. Nothing on
# the page said so -- pet.src was written into the data blob and never
# rendered.
const CFGF    = let d = "configs/synth_$(COL).toml"
    if NOTRUTH && !haskey(ARG, "config")
        error("""
            --notruth needs --config <site toml>.

            The petrophysics default is $d, a synthetic Murray Basin column:
            porosity range, cementation exponent, mg/L per S/m and the clay
            ceiling all come from it, and they set the salinity and clay
            numbers the page quotes. For a field site they are the wrong
            basin, and the page gives no sign of it.

            There is no usable default here. Either pass a config for the
            survey, or pass --config $d deliberately -- the page now names
            its petrophysics source in the provenance line, so an explicit
            synthetic config is visible to a reader instead of silent.
            """)
    end
    abspath_rel(arg("config", d))
end
const SMOOTHF = abspath_rel(arg("smooth", "gate_check/results/smooth_$(COL)_sed.jld2"))
const DLIM    = arg("depthlimit", "")
const SMRDATA = arg("smrdata", "data/smr_data_murray$(COL)T.jld2")
const TIER    = arg("tier", "")
const OUTF    = abspath_rel(arg("out", "figures/report_$(COL).html"))
const ZMAX    = parse(Float64, arg("zmax", "100"))
# THE WINDOW COMES FROM THE GATE WHEN THE GATE RECORDS ONE. --stage4 carries
# `window`, and a --top/--base typed beside it is a second source for one fact:
# on 4 Dec 2026 a page was built with 18.25-34.25 m passed by hand while its own
# verdict table said 17.50-33.50. Flags still override, so a deliberate
# different window is possible, but the default is the artefact's own.
const _S4WIN = let f = arg("stage4", "")
    isempty(f) ? nothing : (w = load(abspath_rel(f))["window"];
                            (Float64(w.top), Float64(w.base)))
end
const WTOP    = haskey(ARG, "top")  ? parse(Float64, ARG["top"])  :
                _S4WIN === nothing  ? 7.5  : _S4WIN[1]
const WBOT    = haskey(ARG, "base") ? parse(Float64, ARG["base"]) :
                _S4WIN === nothing  ? 23.5 : _S4WIN[2]
_S4WIN === nothing || @printf("  window from the stage 4 artefact: %.2f-%.2f m%s\n",
    WTOP, WBOT, (haskey(ARG,"top")||haskey(ARG,"base")) ? "  (OVERRIDDEN by --top/--base)" : "")

# ---- --col DOES NOT SELECT THE INPUTS ---------------------------------------
#
# COL picks the shards inside the gate folder and nothing else -- see its own
# comment above. TEN other things default to 3P: --aem, --snmr, --truth,
# --config, --gate, --sens, --smooth, --smrdata, --top, --base. So
#
#     --col 2Sv2 --name "Test two, brackish" --out report_2Sv2.html
#
# built a page from the 3P ensembles, the 3P truth, the 3P petrophysics and the
# 3P window, labelled it "Test two, brackish", and exited 0. The four commands
# in tools/README_report.md were exactly that, and they ran clean for as long
# as nobody compared the emitted json against the page it replaced.
#
# This refuses instead. Asking for a column other than the default while
# leaving an input at its default is an error naming every flag left behind.
# Passing a flag explicitly is always allowed -- a deliberate cross-column
# build is a real thing and this cannot tell it from an accident, so it
# objects only to the DEFAULT, never to a choice.
if !NOTRUTH && COL != "3P"
    # --gatefile supplies the gate outright, as --gatedir does, and with it the
    # AEM comes from --aemdraws and there is no ladder and no sensitivity store
    # to point at. The first version of this guard demanded --aem, --sens,
    # --gate and --smooth even then, which blocked building a page from a
    # workflow Stage 4 output -- the one case it most needed to allow.
    gateself = haskey(ARG, "gatedir") || haskey(ARG, "gatefile") || haskey(ARG, "stage4")
    base = haskey(ARG, "stage4") ? ("snmr", "truth", "config", "smrdata") :
           haskey(ARG, "gatefile") ?
           ("snmr", "truth", "config", "smrdata", "top", "base") :
           ("aem", "snmr", "truth", "config", "smrdata", "sens", "top", "base")
    left = [f for f in base if !haskey(ARG, f)]
    haskey(ARG, "gatefile") || haskey(ARG, "aemdraws") ||
        ("aem" in left) || nothing
    if !gateself
        haskey(ARG, "gate")   || push!(left, "gate")
        haskey(ARG, "smooth") || push!(left, "smooth")
    end
    isempty(left) || error("""
        --col $COL, but these are still at their 3P defaults:

            $(join(["--" * f for f in left], " "))

        --col selects the shards inside the gate folder and nothing else. Left
        like this the page would be built from 3P inputs and labelled $COL,
        and it would exit 0.

        tools/make_paper_pages.sh holds the per-column flags for the four
        paper columns. Use it, or pass each flag explicitly -- an explicit
        value is never objected to, including a deliberate cross-column one.
        """)
end
# NO DEFAULT BADGE. This read "superseded SNMR data, placeholder", which was
# true of one synthetic run in October and has been stamped on every page
# built since, including field pages whose SNMR is the current delivery. A
# badge is now shown only when --snmr-note says something.
const SNMRNOTE = arg("snmr-note", "")
const FORCE   = haskey(ARG, "force")
# --fragment emits body content only, for a host that supplies its own
# <html>/<head> wrapper. The DEFAULT is a complete standalone document,
# because the point of this file is that it can be sent to someone.
const FRAGMENT = haskey(ARG, "fragment")

isfile(OUTF) && !FORCE && error("""
    $OUTF exists. Pass --force to overwrite it.
    Refusing by default: this script's only output is that one file, and a
    rebuild from different sources should not silently replace a page whose
    provenance line says something else.""")

# ------------------------------------------------------------------ helpers
pct(v, p) = quantile(v, p)
"Bin `vals` into `nb` equal bins on [lo,hi]; values outside are clamped in."
function binrow(vals, lo, hi, nb)
    c = zeros(Int, nb); w = (hi - lo) / nb
    @inbounds for x in vals
        isfinite(x) || continue
        j = clamp(floor(Int, (x - lo) / w) + 1, 1, nb)
        c[j] += 1
    end
    c
end
jnum(x) = isfinite(x) ? (@sprintf("%.6g", x)) : "null"
jarr(v) = "[" * join(jnum.(v), ",") * "]"
jiarr(v) = "[" * join(string.(v), ",") * "]"
jstr(s) = "\"" * replace(string(s), "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n") * "\""

println("make_report.jl  ", Dates.format(now(), "yyyy-mm-dd HH:MM"))

# =========================================================== 1. AEM ensemble
println("\nAEM ensemble")

"""
Pool the post-burn-in T = 1 draws of several Stage 1 folders.

In a function, not at top level, and deliberately: `docs/M2_NOTES.md` records
four soft-scope failures in M1 from exactly this loop shape. At top level
`zall = ...` inside the loop binds a new local each iteration, which here
fails loudly and elsewhere has failed silently.
"""
function pool_aem(dirs)
    mats = Matrix{Float64}[]; per = Int[]
    zall = nothing; zbnd = nothing; σtruth = nothing
    for d in dirs
        isdir(d) || error("AEM folder not found: $d")
        S = load(joinpath(d, "aem_setup.jld2"))
        znall = S["znall_aem"]
        if zall === nothing
            zall = collect(Float64, S["zall_aem"])
            zbnd = collect(Float64, S["zboundaries_aem"])
            if haskey(S, "σ_aem_truth")
                t = collect(Float64, S["σ_aem_truth"])
                # drop the air layer; see the header note
                σtruth = length(t) == length(zall) + 1 ? t[2:end] : t
            else
                σtruth = nothing          # a field site: no truth was simulated
            end
        end
        opt = make_aem_opt(znall, "hypsynth_aem_"; nmax = get(S, "nmax_k", 40))
        opt.xall[:] .= znall
        old = pwd(); cd(d)
        F = try
            transD_GP.assembleTat1(opt, :fstar; temperaturenum = 1, burninfrac = 0.5)
        finally
            cd(old)
        end
        m = 10 .^ (-hcat([f[:] for f in F]...))      # fstar is log10(rho)
        push!(mats, m); push!(per, size(m, 2))
        @printf("  %-28s %5d T=1 draws\n", basename(d), size(m, 2))
    end
    (σ = hcat(mats...), zall = zall, zbnd = zbnd, truth = σtruth, per = per)
end

"""
A field site's AEM draws, read straight out of the trans-D artefact.

pool_aem reassembles the MCMC chains from a Stage 1 folder, which a field run
does not lay out the same way; `aem_td_<site>.jld2` already carries the
subsampled draws, the grid and the layer boundaries. Nothing is synthesised to
look like a Stage 1 folder -- a fake aem_setup.jld2 would be an artefact
claiming a provenance it does not have.
"""
function field_aem(path)
    A = load(path)
    # TWO KEY NAMES FOR ONE THING. The field path writes sigma_draws/zall/zbnd;
    # the synthetic workflow's tools/aem_draws.jl writes sigma/zall_aem. Same
    # array, same units. Requiring only the field spelling meant a workflow run
    # could not be read at all -- "has no `sigma_draws`" on a file holding
    # exactly that under another name.
    sk = haskey(A, "sigma_draws") ? "sigma_draws" : haskey(A, "sigma") ? "sigma" : ""
    zk = haskey(A, "zall") ? "zall" : haskey(A, "zall_aem") ? "zall_aem" : ""
    isempty(sk) && error("--aemdraws $path has neither `sigma_draws` nor `sigma`")
    isempty(zk) && error("--aemdraws $path has neither `zall` nor `zall_aem`")
    σ = Float64.(A[sk])
    zall = collect(Float64, A[zk])
    zbnd = haskey(A, "zbnd") ? collect(Float64, A["zbnd"]) : zall
    size(σ, 1) == length(zall) || error(
        "--aemdraws: sigma_draws has $(size(σ,1)) cells, zall $(length(zall))")
    @printf("  field AEM: %d draws over %d cells from %s\n",
            size(σ, 2), size(σ, 1), basename(path))
    (σ = σ, zall = zall, zbnd = zbnd, truth = nothing, per = [size(σ, 2)])
end

const AEMDRAWS = arg("aemdraws", "")
const AEMPOOL = isempty(AEMDRAWS) ? pool_aem(AEMDIRS) : field_aem(abspath_rel(AEMDRAWS))
σ_aem = AEMPOOL.σ
zall = AEMPOOL.zall
zbnd = AEMPOOL.zbnd
σtruth_aem = AEMPOOL.truth
const NZ = size(σ_aem, 1)
@printf("  pooled %d draws over %d cells, sigma %.3g to %.3g S/m\n",
        size(σ_aem, 2), NZ, minimum(σ_aem), maximum(σ_aem))

# CELL GEOMETRY. The gate defines its cells as `celltop = [0; zall[1:end-1]]`,
# `cellbot = zall` (gate_check/profile_minchi2.jl:66) -- that is, `zall_aem` is
# read as cell BOTTOMS, not as centres, and NOT as `zboundaries_aem`, which is
# the forward model's layer grid and a different set of depths. The same
# convention is what `pinned_two_variant.jl` prints its depth ranges against:
# cells 1-5 come out as 0-1, 1-2, 2-4, 4-5, 5-7 m, which reproduces
# PINNED_TWO_VARIANT.md exactly. Use zboundaries_aem here instead and the
# window picks up the wrong cells and every profile is drawn half a cell out.
celltop = vcat(0.0, zall[1:end-1])
cellbot = collect(Float64, zall)
dz_aem = cellbot .- celltop
winw = [max(0.0, min(cellbot[i], WBOT) - max(celltop[i], WTOP)) for i in 1:NZ]
"""
Truth conductivity averaged onto the AEM cells.

`field_aem` -- the `--aemdraws` reader, which is the one the workflow uses --
returns `truth = nothing`, because it was written for field columns that have
no truth. The consequence on a SYNTHETIC page was silent: `Ctruth_grid` came
out NaN, so the page omitted every true-model line and printed a null window
conductance, while `--truth` sat on the command line unread and `truthC_fine`
was computed from that very file.

`z` in the truth file is CELL CENTRES (see `truth_window_fine`), so the cell
spans z - dz/2 to z + dz/2. Reading it as a cell top puts every truth cell half
a thickness too deep.

The per-cell value is the THICKNESS-WEIGHTED ARITHMETIC MEAN, not the
geometric mean. The window quantity is a conductance, the integral of sigma
with depth, and only the arithmetic mean makes `sum(sigma .* winw)` reproduce
that integral. On this suite the two means differ by about 1.6x, so the choice
is not cosmetic. Agreement with `truth_window_fine`, computed independently on
the fine grid, is checked below and is what would catch getting this wrong.
"""
function truth_on_grid(path, ctop, cbot)
    isfile(path) || return nothing
    T = JLD2.load(path)
    all(haskey(T, k) for k in ("z", "σ_bulk", "dz")) || return nothing
    z = Float64.(T["z"]); sb = Float64.(T["σ_bulk"])
    dzr = T["dz"]
    dzt = dzr isa AbstractArray ? Float64.(dzr) : fill(Float64(dzr), length(z))
    ftop = z .- dzt ./ 2; fbot = z .+ dzt ./ 2      # z is the CENTRE
    out = similar(ctop, Float64)
    for i in eachindex(ctop)
        num = 0.0; den = 0.0
        for j in eachindex(ftop)
            ov = min(fbot[j], cbot[i]) - max(ftop[j], ctop[i])
            ov > 0 || continue
            num += sb[j] * ov; den += ov
        end
        out[i] = den > 0 ? num / den : NaN
    end
    any(isfinite, out) ? out : nothing
end

if σtruth_aem === nothing && !NOTRUTH
    σtruth_aem = truth_on_grid(TRUTHF, celltop, cellbot)
    σtruth_aem === nothing ?
        @printf("  no truth on this grid: %s has no z/sigma_bulk/dz\n", basename(TRUTHF)) :
        @printf("  truth resampled onto the %d AEM cells from %s\n",
                length(celltop), basename(TRUTHF))
end
# THE TRUE WINDOW CONDUCTANCE IS AN INTEGRAL, so compute it as one, on the
# truth's own grid, restricted to the window. It is NOT `sum(sigma_cell .*
# winw)`: the AEM grid is log-spaced and the window edges do not land on its
# cell boundaries, so that form multiplies a whole-cell mean by a partial
# thickness. On 2P the window ends inside cell 19, 33.882-36.398 m, whose mean
# sigma is 0.376 S/m because the conductive section below the aquifer base
# falls in it; mean x 0.368 m gave 0.1384 S where the integral over that sliver
# is 0.0839 S. That one cell was the whole 0.0328 dex (8%) discrepancy against
# the fine-grid value, and it inflated the truth upward -- toward looking
# better resolved than it is.
#
# sigma_aem_truth stays as the per-cell means: they are what the profile panel
# DRAWS, where a whole-cell mean is the right thing.
Ctruth_grid = σtruth_aem === nothing ? NaN : truth_window_fine(TRUTHF, WTOP, WBOT)
@printf("  window %.1f-%.1f m: support %.4f m over %d of %d cells\n",
        WTOP, WBOT, sum(winw), count(>(1e-9), winw), NZ)
Ctruth_fine_check = σtruth_aem === nothing ? NaN : truth_window_fine(TRUTHF, WTOP, WBOT)
if isfinite(Ctruth_grid)
    @printf("  true window conductance %.4f S (integral over %.2f-%.2f m)\n",
            Ctruth_grid, WTOP, WBOT)
    # Same integral, and the page carries both fields, so they must be equal.
    # They are kept separate only because a field page has no truth at all.
    let cf = Ctruth_fine_check
        if isfinite(cf) && cf > 0
            d = abs(log10(Ctruth_grid / cf))
            # Both are now the same integral by two routes -- one straight on
            # the truth grid, one via the AEM cells -- so they agree to the
            # grid discretisation and nothing else. They came apart by 0.0315
            # dex while the cell convention was wrong, which is how that was
            # caught; treat any gap above 0.02 dex as a defect, not as noise.
            @printf("    fine-grid integral %.4f S, %.4f dex apart%s\n", cf, d,
                    d > 0.02 ? "  <-- CHECK THIS: the two routes should agree" : "  (agrees)")
        end
    end
else
    @printf("  no truth on this grid; the page omits every true-model line\n")
end

const AEM_LO, AEM_HI, AEM_NB = -3.3, 0.6, 78
aem_hist = [binrow(log10.(view(σ_aem, i, :)), AEM_LO, AEM_HI, AEM_NB) for i in 1:NZ]
aem_p05 = [pct(view(σ_aem, i, :), 0.05) for i in 1:NZ]
aem_p50 = [pct(view(σ_aem, i, :), 0.50) for i in 1:NZ]
aem_p95 = [pct(view(σ_aem, i, :), 0.95) for i in 1:NZ]

# ========================================================== 2. SNMR ensemble
println("\nSNMR ensemble")
isfile(SNMRF) || error("SNMR file not found: $SNMRF")
SN = load(SNMRF)
# A Stage 2 synthetic output carries `ens`, a vector of per-ensemble matrices.
# A field run's smr_transd_<site>.jld2 carries `theta`, already pooled, and
# `znall` for the depths. Both are read here rather than converted, so no
# intermediate file has to be written claiming to be something it is not.
local snmr_ens, zsmr, θ_smr, nens_str
if haskey(SN, "ens")
    snmr_ens = SN["ens"]
    zsmr = collect(Float64, SN["zsmr"])
    θ_smr = hcat([Float64.(M) for M in snmr_ens]...)
    nens_str = "$(length(snmr_ens)) ensembles"
elseif haskey(SN, "theta")
    θ_smr = Float64.(SN["theta"])
    # zbnd, NOT znall. setupz returns (zall, znall, zbnd) and the stages call
    # ZBND the model grid -- fieldconfig.jl:496 says so: "`zbnd` is what the
    # stages call `zsmr`". znall is a uniform 1 m sequence running 0.5 to 59.5
    # m, which is not the model's depth axis at all. Plotting the 60 cells
    # against it drew a cell whose true depth is 132 m at 56 m and squeezed a
    # 147 m model into the top 60 m of the panel.
    zsmr = collect(Float64, SN["zbnd"])
    snmr_ens = [θ_smr]
    nens_str = "$(get(SN, "nensembles", 1)) ensembles, pooled on file"
else
    error("$SNMRF carries neither `ens` nor `theta`; it is not an SNMR posterior")
end
@printf("  %-28s %s, %d draws over %d depths\n",
        basename(SNMRF), nens_str, size(θ_smr, 2), size(θ_smr, 1))
if size(θ_smr, 2) < 50
    @warn "only $(size(θ_smr,2)) SNMR draws: this file is a point estimate, not a posterior, and its histogram will be a single line"
end
const NS = size(θ_smr, 1)
const SNMR_LO, SNMR_HI, SNMR_NB = 0.0, 0.45, 60
snmr_hist = [binrow(view(θ_smr, i, :), SNMR_LO, SNMR_HI, SNMR_NB) for i in 1:NS]
snmr_p05 = [pct(view(θ_smr, i, :), 0.05) for i in 1:NS]
snmr_p50 = [pct(view(θ_smr, i, :), 0.50) for i in 1:NS]
snmr_p95 = [pct(view(θ_smr, i, :), 0.95) for i in 1:NS]

# ---- the true SNMR water content, on the ensemble's own depth grid
TR = NOTRUTH ? Dict{String,Any}() : load(TRUTHF)
θtrue_smr = if NOTRUTH
    Float64[]
elseif haskey(TR, "θ_smrgrid") && length(TR["θ_smrgrid"]) == NS
    collect(Float64, TR["θ_smrgrid"])
else
    zt = collect(Float64, TR["zsmr"]); vt = collect(Float64, TR["θ_smrgrid"])
    [vt[argmin(abs.(zt .- z))] for z in zsmr]
end

# ============================================================== 3. the gate
println("\nGate")
solved(m) = !isempty(m) && all(isfinite, m) && !any(isnan, m) && !all(x -> x == -2.0, m)
onbound(m, mb) = findall(x -> x <= mb[1] + 1e-9 || x >= mb[2] - 1e-9, m)

"""
Merge the gate stores into one node set.

A node present in both stores keeps the LOWER misfit and the model that goes
with it: a sweep returns an upper bound on min chi2, not min chi2, so the
lowest solve ever obtained at a node is the one that stands
(`gate_check/results/EDGE_2P.md` records the same rule).
"""
function merge_gate(paths)
    nodes = Dict{Float64,NamedTuple}()
    mbounds = nothing; ndata = nothing; chiref = Inf; thick = nothing
    unsolved = Tuple{Float64,String}[]
    for p in paths
        isfile(p) || error("gate store not found: $p")
        P = load(p)
        chi = haskey(P, "min_chi2") ? P["min_chi2"] : P["chi2"]
        C   = haskey(P, "conductance") ? P["conductance"] : (10 .^ P["lt"]) .* P["thick"]
        mbounds === nothing && (mbounds = collect(Float64, P["mbounds"]))
        collect(Float64, P["mbounds"]) == mbounds ||
            error("gate stores disagree on parameter bounds: $(P["mbounds"]) vs $mbounds")
        ndata === nothing && (ndata = Int(P["ndata"]))
        thick === nothing && (thick = Float64(P["thick"]))
        chiref = min(chiref, Float64(P["chiref"]))
        for i in eachindex(C)
            m = collect(Float64, P["models"][i])
            if !solved(m) || !isfinite(chi[i])
                push!(unsolved, (C[i], basename(p))); continue
            end
            k = round(C[i], digits = 6)
            if !haskey(nodes, k) || chi[i] < nodes[k].chi2
                nodes[k] = (chi2 = Float64(chi[i]), model = m, src = basename(p))
            end
        end
        @printf("  %-28s %d nodes\n", basename(p), length(C))
    end
    (nodes = nodes, mbounds = mbounds, ndata = ndata, chiref = chiref,
     thick = thick, unsolved = unsolved)
end

"""
Read a UNIFORM-WINDOW gate run folder into the same node set.

The uniform gate stores a different shape: `models` is a Dict keyed
"C_start_lambda2" rather than a vector parallel to C, the thickness is `L`,
the bounds are `bounds`, and the threshold is stored outright. There is no
`chiref`, so the profile minimum is computed here, which is what the relative
rule uses anyway.

AT EACH CONDUCTANCE THE LOWEST CHI2 OVER EVERY SOLVE WINS -- every lambda2
rung, every start, every shard, and the bisection trials too. That is
UniformVerdict's rule and there is no second rule here; a median would reject
a value another start has already proved admissible.
"""
function read_uniform(dir)
    isdir(dir) || error("uniform gate folder not found: $dir")
    fs = filter(f -> endswith(f, ".jld2") &&
                (startswith(f, "shard_$(COL)_") || startswith(f, "bisect_$(COL)")),
                readdir(dir))
    isempty(fs) && error("no shard_$(COL)_* or bisect_$(COL)* in $dir")
    nodes = Dict{Float64,NamedTuple}()
    # THE WHOLE LADDER PER CONDUCTANCE, not just the winner. The page showed
    # the lowest-misfit model, which is the lambda2 = 0.01 rung: on 2Pv2 at
    # C = 0.7449 S that draws the cover as two spikes near 1.5 S/m with
    # 0.01-0.03 S/m between, where the truth is 0.25-0.53 S/m, and its chi2 of
    # about 26 for N = 42 is below N -- it is fitting the noise. The smoothest
    # rung that still fits is the honest picture of what the data require.
    ladder = Dict{Float64,Dict{Float64,NamedTuple}}()
    mbounds = nothing; ndata = nothing; thick = nothing
    unsolved = Tuple{Float64,String}[]
    for f in fs
        P = load(joinpath(dir, f))
        haskey(P, "models") || continue
        # A BISECTION ARTEFACT HAS NO PARALLEL C ARRAY. uniform_bisect.jl saves
        # `models` keyed "C_start_lambda2" and the trials' chi2 under
        # starts_<end>, so the old `haskey(P,"C")` test skipped every bisect
        # file and the trials never reached the slider -- which is why the page
        # stopped at the profile nodes.
        if !haskey(P, "C")
            mbounds === nothing && haskey(P, "mbounds") && (mbounds = collect(Float64, P["mbounds"]))
            thick === nothing && haskey(P, "L") && (thick = Float64(P["L"]))
            chi_of = Dict{Float64,Float64}()
            for k in ("starts_upper", "starts_lower")
                haskey(P, k) || continue
                for t in P[k]
                    Ct = t isa NamedTuple ? t.C : first(t)
                    ct = t isa NamedTuple ? t.chi2 : t[2]
                    isfinite(ct) && (chi_of[round(Ct, digits = 6)] = ct)
                end
            end
            for (key, m0) in P["models"]
                parts = split(String(key), "_")
                length(parts) == 3 || continue
                Ct = tryparse(Float64, parts[1]); l2 = tryparse(Float64, parts[3])
                (Ct === nothing || l2 === nothing) && continue
                m = collect(Float64, m0); solved(m) || continue
                k6 = round(Ct, digits = 6)
                haskey(chi_of, k6) || continue      # a trial with no recorded chi2
                chi = chi_of[k6]
                get!(ladder, k6, Dict{Float64,NamedTuple}())
                # the bisector caches one chi2 per trial, at the final rung, so
                # every rung of a trial carries that same value; it is recorded
                # only against the rung it was measured at.
                # TRIAL, not a ladder. uniform_bisect.jl caches one chi2 per
                # trial, at the final rung, so a trial can only ever present
                # the 0.01 rung. Flagging that as "fits only with a rough
                # model" would report MISSING DATA as a property of the
                # ground, so trials are tagged and excluded from that claim.
                # ACCEPT WHATEVER RUNG THIS ARTEFACT SAVED. An all-rungs
                # bisection saves 0.01; a --lam2min 10 one saves 10.0, and
                # requiring 0.01 threw those away -- which is every smooth
                # model the floored bisections found.
                ladder[k6][l2] = (chi2 = chi, model = m, src = f,
                                  trial = !(haskey(P, "lam2min") && P["lam2min"] > 0))
                if !haskey(nodes, k6) || chi < nodes[k6].chi2
                    nodes[k6] = (chi2 = chi, model = m, src = f)
                end
            end
            @printf("  %-34s %d trial models\n", f, length(P["models"]))
            continue
        end
        mbounds === nothing && haskey(P, "bounds") && (mbounds = collect(Float64, P["bounds"]))
        ndata === nothing && haskey(P, "ndata") && (ndata = Int(P["ndata"]))
        thick === nothing && haskey(P, "L") && (thick = Float64(P["L"]))
        for i in eachindex(P["C"])
            C = P["C"][i]; chi = P["chi2"][i]
            key = "$(C)_$(P["start"][i])_$(P["lambda2"][i])"
            haskey(P["models"], key) || continue
            m = collect(Float64, P["models"][key])
            if !solved(m) || !isfinite(chi)
                push!(unsolved, (C, f)); continue
            end
            k = round(C, digits = 6)
            l2 = Float64(P["lambda2"][i])
            get!(ladder, k, Dict{Float64,NamedTuple}())
            if !haskey(ladder[k], l2) || chi < ladder[k][l2].chi2
                ladder[k][l2] = (chi2 = Float64(chi), model = m, src = f, trial = false)
            end
            if !haskey(nodes, k) || chi < nodes[k].chi2
                nodes[k] = (chi2 = Float64(chi), model = m, src = f)
            end
        end
        @printf("  %-34s %d solves, %d models\n", f, length(P["C"]), length(P["models"]))
    end
    isempty(nodes) && error("no solved model with a finite chi2 in $dir")
    # TRIAL-ONLY CONDUCTANCES ARE NOT SHOWN. Ruled 25 Nov 2026. A bisection
    # trial has only the 0.01 rung on disk, so it can offer no smooth model;
    # leaving it on the slider made the reader step from smooth models into
    # rough ones near the edge with nothing to explain the change. They are
    # dropped from the page and counted in the log instead.
    trialonly = [C for (C, r) in ladder if all(v -> get(v, :trial, false), values(r))]
    for C in trialonly
        delete!(ladder, C); delete!(nodes, C)
    end
    isempty(trialonly) ||
        @printf("  %d trial-only conductances dropped from the page (0.01 rung alone): %s\n",
                length(trialonly),
                join([@sprintf("%.4f", c) for c in sort(trialonly)], ", "))
    isempty(nodes) && error("every conductance in $dir is a bisection trial; no full ladder to show")
    # mbounds may be absent here: a folder holding only bisections written
    # before the bisector recorded them has none. That is not fatal for a
    # merged read -- another folder supplies them -- so the requirement moved
    # to read_uniform_many, which is where "none of the folders had them" can
    # actually be decided.
    (nodes = nodes, ladder = ladder, mbounds = mbounds, ndata = ndata,
     chiref = minimum(v.chi2 for v in values(nodes)), thick = thick, unsolved = unsolved)
end

# --gatedir selects the uniform-window gate; --gate keeps the old stores, so
# the pages built before the uniform formulation still rebuild unchanged.
# A COMMA LIST. The tagged run folder is the record and is never written to,
# so extra ladders and rung-floored bisections live in their own folders and
# are merged here. Later folders win ties only by having a lower chi2, the
# same rule as within a folder.
const GATEDIR = arg("gatedir", "")
const GATEDIRS = [strip(x) for x in split(GATEDIR, ",") if !isempty(strip(x))]
function read_uniform_many(dirs)
    acc = nothing
    for d in dirs
        r = read_uniform(abspath_rel(d))
        if acc === nothing
            acc = (nodes = r.nodes, ladder = r.ladder, mbounds = r.mbounds,
                   ndata = r.ndata, thick = r.thick, unsolved = copy(r.unsolved))
            continue
        end
        r.mbounds === nothing || acc.mbounds === nothing || r.mbounds == acc.mbounds ||
            error("gate folders disagree on parameter bounds: $(r.mbounds) vs $(acc.mbounds)")
        acc = merge(acc, (mbounds = acc.mbounds === nothing ? r.mbounds : acc.mbounds,
                          ndata   = acc.ndata   === nothing ? r.ndata   : acc.ndata,
                          thick   = acc.thick   === nothing ? r.thick   : acc.thick))
        r.ndata === nothing || acc.ndata === nothing || r.ndata == acc.ndata ||
            error("gate folders disagree on ndata: $(r.ndata) vs $(acc.ndata)")
        for (C, v) in r.nodes
            (!haskey(acc.nodes, C) || v.chi2 < acc.nodes[C].chi2) && (acc.nodes[C] = v)
        end
        for (C, rungs) in r.ladder
            tgt = get!(acc.ladder, C, Dict{Float64,NamedTuple}())
            for (l2, v) in rungs
                (!haskey(tgt, l2) || v.chi2 < tgt[l2].chi2) && (tgt[l2] = v)
            end
        end
        append!(acc.unsolved, r.unsolved)
    end
    acc === nothing && error("no gate folder given")
    acc.mbounds === nothing &&
        error("none of the gate folders records the parameter bounds: " * join(dirs, ", "))
    (nodes = acc.nodes, ladder = acc.ladder, mbounds = acc.mbounds, ndata = acc.ndata,
     chiref = minimum(v.chi2 for v in values(acc.nodes)), thick = acc.thick,
     unsolved = acc.unsolved)
end
"""
A field site's gate, from aem_profile_<site>.jld2.

The field solver sweeps CONDUCTIVITY over the window and keeps one model per
node under adaptive damping; the synthetic gate sweeps CONDUCTANCE and keeps a
fixed lambda^2 ladder. The nodes are converted to conductance here, using the
window thickness the profile records, so the page's axis means the same thing
in both cases. There is no ladder, so each node is given a single rung and the
page's smoothest-that-fits toggle has nothing to choose between -- which is
the truth about this solver, not a gap to paper over.
"""
function read_field_gate(path)
    P = load(path)
    for k in ("models", "targets", "chi2_prof", "win", "zall")
        haskey(P, k) || error("--gatefile $path has no `$k`")
    end
    M = Float64.(P["models"]); tg = Float64.(P["targets"]); ch = Float64.(P["chi2_prof"])
    w = Float64.(P["win"]); L = w[2] - w[1]
    size(M, 2) == length(tg) == length(ch) ||
        error("--gatefile: models $(size(M)) against $(length(tg)) targets and $(length(ch)) chi2")
    nodes = Dict{Float64,NamedTuple}()
    ladder = Dict{Float64,Dict{Float64,NamedTuple}}()
    for i in eachindex(tg)
        isfinite(ch[i]) || continue
        C = round(tg[i] * L, digits = 6)          # S/m over the window -> S
        nt = (chi2 = ch[i], model = M[:, i], src = basename(path))
        nodes[C] = nt
        ladder[C] = Dict(1.0 => merge(nt, (trial = false,)))
    end
    isempty(nodes) && error("--gatefile $path has no finite nodes")
    mb = [Float64(get(P, "bound_lo", -4.0)), Float64(get(P, "bound_hi", 0.5))]
    @printf("  field gate: %d nodes, window %.2f-%.2f m (L = %.3f m), misfit %.3f to %.3f\n",
            length(nodes), w[1], w[2], L, minimum(ch[isfinite.(ch)]), maximum(ch[isfinite.(ch)]))
    (nodes = nodes, ladder = ladder, mbounds = mb, ndata = Int(get(P, "ndata", 0)),
     chiref = minimum(v.chi2 for v in values(nodes)), thick = L,
     unsolved = Tuple{Float64,String}[])
end

"""
The WORKFLOW's own gate, from outputs/<name>/stage4_<name>.jld2.

This is what `run_site.jl` stage 4 writes, and until 4 Dec 2026 this script
could not read it: --gate wanted the old gate_check stores, --gatedir a uniform
gate run folder, --gatefile a field profile. So the workflow produced a verdict
table and no page, and the paper's pages came from a DIFFERENT gate --
gate_check/uniform_gate.jl, run by hand. Stage 4 now keeps its per-node models
(it always computed them and discarded them), which is the only thing that was
missing.

STAGE 4'S OWN EDGES ARE REPORTED AND COMPARED. The page decides admissibility
by chi2 <= ndata + 3.84 per node; Stage 4 also runs its own bisection and
stores edge_lo_dex / edge_hi_dex. Those are two different estimates of the same
band and they can disagree -- a hand-built adapter on 4 Dec put 5.708 S on a
page whose run reported 8.820 S. They are checked against each other here and
the difference is printed, loudly if it is large.
"""
function read_stage4(path)
    P = load(path)
    for k in ("Cg", "node_models", "node_chi2", "thick", "ndata", "sigma_bounds", "window")
        haskey(P, k) || error("--stage4 $path has no `$k`" *
            (k == "node_models" ? ": this Stage 4 predates saving them, so no " *
             "gate-models panel can be drawn. Re-run stage 4." : ""))
    end
    Cg = vec(Float64.(P["Cg"])); ch = vec(Float64.(P["node_chi2"]))
    # TWO SHAPES IN THE WILD. stage4_gate_v2.jl preallocates a Matrix
    # (ncell x nnode); the two-pass gate that produced the 4 Dec artefact
    # collects a Vector of per-node Vectors instead. Reading only the Matrix
    # threw `MethodError: no method matching size(::Vector{Vector{Float64}}, 2)`
    # and no page was drawn. Normalise here, once, rather than branching below.
    # Note `v[:, 1]` on a Vector is LEGAL and returns the whole vector, so the
    # vector-of-vectors shape does not fail at the indexing site -- it fails
    # later, as `Float64` broadcast over a Vector{Vector{Float64}}. Normalising
    # at every entry point is what keeps that from recurring.
    function as_matrix(x, what)
        x isa AbstractVector && !isempty(x) && first(x) isa AbstractVector || return Float64.(x)
        ncell = maximum(length, x)
        all(length(v) == ncell for v in x) ||
            error("--stage4: $what has per-node lengths $(unique(length.(x))); " *
                  "they index a single depth grid, so this artefact is inconsistent")
        reduce(hcat, Vector{Float64}.(x))
    end
    M = as_matrix(P["node_models"], "node_models")
    L = Float64(P["thick"])
    size(M, 2) == length(Cg) == length(ch) ||
        error("--stage4: node_models $(size(M)) against $(length(Cg)) nodes and $(length(ch)) chi2")
    # BOTH MODELS FOR EVERY CONDUCTANCE, which is what the page's
    # smoothest-that-fits toggle exists for:
    #
    #   nodes[C]       the LOWEST-MISFIT model, from whichever lambda^2 reached
    #                  the smallest chi2 at that node
    #   ladder[C][l2]  EVERY lambda^2's model at that node, so
    #                  smoothest_that_fits() can pick the smoothest rung whose
    #                  chi2 still clears the threshold
    #
    # The first version of this reader built a one-rung ladder and set
    # NOLADDER, which turned the toggle off -- it would have shipped a page
    # that could only ever show the roughest fit. The models were already in
    # the artefact: Stage 4 saves its whole sweep NamedTuple per lambda^2, and
    # that now includes `models`. 3 x 65 x 15 Float64 is 22 kB.
    nodes = Dict{Float64,NamedTuple}(); ladder = Dict{Float64,Dict{Float64,NamedTuple}}()
    SW = get(P, "sweeps", Dict{String,Any}())
    for i in eachindex(Cg)
        isfinite(ch[i]) || continue
        C = round(Cg[i], digits = 6)
        nodes[C] = (chi2 = ch[i], model = M[:, i], src = basename(path))
        rungs = Dict{Float64,NamedTuple}()
        for (k, W) in SW
            l2 = tryparse(Float64, String(k)); l2 === nothing && continue
            hasproperty(W, :models) || continue      # a Stage 4 from before this
            c = Float64(W.chi2[i]); isfinite(c) || continue
            WM = as_matrix(W.models, "sweeps[$k].models")
            rungs[l2] = (chi2 = c, model = Vector{Float64}(WM[:, i]),
                         src = basename(path), trial = false)
        end
        ladder[C] = isempty(rungs) ?
            Dict(1.0 => (chi2 = ch[i], model = M[:, i], src = basename(path),
                         trial = false)) : rungs
    end
    nr = isempty(ladder) ? 0 : maximum(length(v) for v in values(ladder))
    @printf("  per-node rungs: %d (lowest-misfit model and every lambda^2's, so the\n", nr)
    @printf("    smoothest-that-fits toggle has something to choose from)\n")
    isempty(nodes) && error("--stage4 $path has no finite node chi2")
    w = P["window"]; nd = Int(P["ndata"]); tabs = nd + 3.84
    adm = [c for c in sort(collect(keys(nodes))) if nodes[c].chi2 <= tabs]
    @printf("  workflow gate: %d nodes, window %.2f-%.2f m (L = %.3f m), N = %d\n",
            length(nodes), w.top, w.base, L, nd)
    if haskey(P, "edge_lo_dex") && haskey(P, "edge_hi_dex") && !isempty(adm)
        slo, shi = 10^Float64(P["edge_lo_dex"])*L, 10^Float64(P["edge_hi_dex"])*L
        plo, phi = minimum(adm), maximum(adm)
        @printf("  band: this page %.5f-%.4g S (nodes at chi2 <= %.2f); stage 4's own bisection %.5f-%.4g S\n",
                plo, phi, tabs, slo, shi)
        d = max(abs(log10(phi/shi)), abs(log10(plo/slo)))
        d > 0.05 && @printf("""
  WARNING: the two differ by %.3f dex. The page shows NODES; stage 4's edges come
    from a bisection BETWEEN nodes, so its band is the wider and more precise one.
    QUOTE STAGE 4's. A hand-built adapter on 4 Dec 2026 put 5.708 S on a page
    whose own run reported 8.820 S, which is this gap unflagged.\n""", d)
    end
    # THE GATE'S OWN VERDICT ON ITS OWN BAND, carried to the page. The 4 Dec
    # run set verified = false -- the fine grid's end nodes were inadmissible,
    # so the bracket was lost and both edges were set by extended search, not
    # bisection. A page that draws that band without saying so is the defect
    # that put 5.708 S on a page whose run reported 8.820 S. Default true only
    # because artefacts written before the flag existed had no unverified case.
    ver  = haskey(P, "verified") ? Bool(P["verified"]) : true
    note = String(get(P, "verify_note", ""))
    ver || @printf("  UNVERIFIED: %s\n    The page will carry this and the band must not be quoted.\n", note)
    if haskey(P, "edge_lo_open") || haskey(P, "edge_hi_open")
        ol = get(P, "edge_lo_open", false); oh = get(P, "edge_hi_open", false)
        (ol || oh) && @printf("  edges OPEN: lower %s, upper %s\n", ol, oh)
    end
    mb = collect(Float64, P["sigma_bounds"]) |> x -> [log10(x[1]), log10(x[2])]
    # EVERYTHING THE MISFIT-VS-CONDUCTANCE PANEL NEEDS TO SHOW THE EVIDENCE
    # RATHER THAN A VERDICT. Ruled by the user 6 Dec 2026: "plot misfit vs
    # conductance and the models and let the user decide." So, per node: did the
    # best solve settle or hit the step cap (a capped chi2 is an upper bound);
    # per rung: the chi2 curve each lambda2 produced, so the reader sees the
    # minimum being taken; the artefact's own two edges; and the edge finder's
    # probes, which are the only record of what happened BETWEEN nodes. The
    # probes come from a sidecar `edge_probes*.txt` beside the artefact
    # ("n C chi2|capped/unsettled" per line, scraped from the run log until the
    # gate saves them itself), because nothing else kept them.
    goodv = haskey(P, "node_settled") ? collect(Bool, P["node_settled"]) :
            haskey(P, "node_good") ? collect(Bool, P["node_good"]) : fill(true, length(Cg))
    capv  = haskey(P, "node_capped") ? collect(Bool, P["node_capped"]) : fill(false, length(Cg))
    rungs = Dict{String,Vector{Float64}}()
    for (k, W) in SW
        hasproperty(W, :chi2) || continue
        rungs[String(k)] = [Float64(x) for x in W.chi2]
    end
    edges = (lo = get(P, "edge_lo_C", NaN), hi = get(P, "edge_hi_C", NaN),
             lo_kind = String(get(P, "edge_lo_kind", "")), hi_kind = String(get(P, "edge_hi_kind", "")))
    probes = NamedTuple{(:n, :C, :chi2, :capped),Tuple{Int,Float64,Float64,Bool}}[]
    for f in filter(f -> startswith(f, "edge_probes") && endswith(f, ".txt"), readdir(dirname(path)))
        for ln in eachline(joinpath(dirname(path), f))
            t = split(strip(ln)); length(t) == 3 || continue
            n = tryparse(Int, t[1]); c = tryparse(Float64, t[2]); n === nothing || c === nothing && continue
            capped = startswith(t[3], "capped"); x = capped ? NaN : something(tryparse(Float64, t[3]), NaN)
            push!(probes, (n = n, C = c, chi2 = x, capped = capped))
        end
    end
    isempty(probes) || @printf("  edge probes: %d read from sidecar(s) beside the artefact (%d capped)\n",
                               length(probes), count(p -> p.capped, probes))
    (nodes = nodes, ladder = ladder, mbounds = mb, ndata = nd,
     chiref = minimum(v.chi2 for v in values(nodes)), thick = L,
     unsolved = Tuple{Float64,String}[], verified = ver, verify_note = note,
     settled = Dict(round(Cg[i], digits = 6) => goodv[i] for i in eachindex(Cg)),
     capped = Dict(round(Cg[i], digits = 6) => capv[i] for i in eachindex(Cg)),
     rungs = rungs, rung_C = [round(c, digits = 6) for c in Cg], edges = edges, probes = probes)
end

const STAGE4F = arg("stage4", "")
const GATEFILE = arg("gatefile", "")
# A field profile keeps ONE model per node under adaptive damping, so the
# smoothest-that-fits toggle has no ladder to choose from. The page disables
# it and says why, rather than leaving a control that does nothing.
# --gatefile has one model per node under adaptive damping, so nothing to
# choose from. --stage4 DOES have a ladder (one model per lambda^2 per node),
# so the toggle stays live.
const NOLADDER = !isempty(GATEFILE)
const G = !isempty(STAGE4F)  ? read_stage4(abspath_rel(STAGE4F)) :
          !isempty(GATEFILE) ? read_field_gate(abspath_rel(GATEFILE)) :
          isempty(GATEDIR)   ? merge_gate(GATEF) : read_uniform_many(GATEDIRS)
nodes = G.nodes; mbounds = G.mbounds; ndata = G.ndata
chiref = G.chiref; thick = G.thick; unsolved = G.unsolved
const TABS = ndata + 3.84
Cs = sort(collect(keys(nodes)))
@printf("  bounds %.1f to %.5f (log10 sigma) -> %.3g to %.3g S/m\n",
        mbounds[1], mbounds[2], 10^mbounds[1], 10^mbounds[2])
@printf("  N = %d data, absolute threshold chi2 <= %.2f\n", ndata, TABS)

if !isempty(unsolved)
    println("\n  NODES WITH NO STORED MODEL -- no solve met the conductance constraint there.")
    println("  They are not part of the admissible range; nothing is drawn for them.")
    for (c, s) in sort(unsolved, by = first)
        @printf("    C = %8.4f S   (%s)\n", c, s)
    end
end

adm = [c for c in Cs if nodes[c].chi2 <= TABS]
isempty(adm) && error("no admissible node has a stored model")
bestC = Cs[argmin([nodes[c].chi2 for c in Cs])]
const CHIBEST = nodes[bestC].chi2
# chiref = min(unconstrained multi-start, min over constrained nodes) -- the
# definition in DECISIONS.md. The stores stopped half way: profile_3P_sed took
# the min over ITS OWN twelve nodes, and edges_3P_sed2 was seeded with that
# number and recorded it unchanged as its own `chiref_unconstrained`, so the
# bisection nodes it then added were never allowed to lower it. Applying the
# definition to the merged set is what this line does.
const CHIREF_USED = min(chiref, CHIBEST)
const TREL = CHIREF_USED + 3.84
@printf("\n  %d nodes with models, %d of them admissible: %.4f to %.4f S\n",
        length(Cs), length(adm), minimum(adm), maximum(adm))
@printf("  lowest misfit over the merged nodes: %.4f at C = %.4f S\n", CHIBEST, bestC)

# chiref is what the stores recorded and what the PUBLISHED relative edge was
# measured against, so the threshold drawn on the page stays chiref + 3.84.
# Merging the bisection nodes in can turn up a node below it -- the same
# pathology DECISIONS.md records for the unconstrained solve, one level down --
# and when it does the relative threshold is too high by that much. Said here
# rather than quietly re-based, because re-basing would restate a published
# edge from a script whose job is to draw one.
@printf("\n  REFERENCE MISFIT\n")
@printf("  chiref recorded in the stores : %.4f\n", chiref)
@printf("  lowest over the merged nodes  : %.4f at C = %.4f S\n", CHIBEST, bestC)
@printf("  chiref USED (the lower)       : %.4f  -> relative threshold %.3f\n",
        CHIREF_USED, TREL)
if CHIBEST < chiref - 1e-9
    @printf("  The stores' chiref was NOT the minimum; the lower value is used.\n")
    @printf("  The absolute rule, which drives, is unaffected.\n")
end

# ---- reproduce the published pinned counts, as a check on the predicate
println("\n  cells on a stated limit, recomputed from the stored models:")
for c in Cs
    nb = length(onbound(nodes[c].model, mbounds))
    @printf("    C = %7.4f S  chi2 %9.3f  %2d on a limit  (%s)\n",
            c, nodes[c].chi2, nb, nodes[c].src)
end
let want = Dict(0.0506 => 3, 0.2014 => 2, 0.2260 => 5, 0.2845 => 4, 0.4319 => 13),
    bad = String[]
    for (c, n) in want
        haskey(nodes, c) || continue
        got = length(onbound(nodes[c].model, mbounds))
        got == n || push!(bad, @sprintf("C=%.4f got %d want %d", c, got, n))
    end
    if isempty(bad)
        println("  CHECK: counts reproduce gate_check/results/PINNED_TWO_VARIANT.md")
    else
        @warn "pinned counts do NOT reproduce PINNED_TWO_VARIANT.md: $(join(bad, "; "))"
    end
end

# ---- SNMR DATA FIT.
#
# THE FORWARD IS EXACT, NOT APPROXIMATED. `tools/smr_data.jl` calls
# SNMRForward.forward and stores `Matrix(F.kernel)` (nz x nq) and `F.dz`
# (nz-1). Forwarding a water content w off those stored arrays reproduces the
# stored `V0_clean` to a relative error of 0.000e+00 when, and only when, the
# depth integral is a TRAPEZOID over the kernel nodes:
#
#     V_q = | sum_i  dz_i * ( K[i,q] w[i] + K[i+1,q] w[i+1] ) / 2 |
#
# A lower- or upper-rectangle sum is 2.8% out and a plain diagonal dz weighting
# 1.5%, against a noise level that is 0.3-0.5% of signal -- so either would show
# every model as a 3-5 sigma misfit for a reason that is arithmetic, not data.
# The weights are folded into one nq x nz matrix so the whole ensemble is a
# single multiply.
#
# TWO INPUT SHAPES. The synthetic `smr_data_*.jld2` carries qgrid, <tier>_V,
# <tier>_sigma and the kernel, so the predicted envelope can be drawn. The
# field `smr_transd_*.jld2` carries q, phi and sigma_hat but NO kernel, so the
# measurements and the noise are drawn and the envelope is not.
function trapweights(K, dz)
    nz, nq = size(K); A = zeros(ComplexF64, nq, nz)
    for q in 1:nq
        A[q, 1] += dz[1] * K[1, q] / 2
        for i in 2:nz-1; A[q, i] += (dz[i-1] + dz[i]) * K[i, q] / 2; end
        A[q, nz] += dz[nz-1] * K[nz, q] / 2
    end
    A
end

SNMR_ENV = nothing          # set when the inversion kernel can be rebuilt
SNMR_INV = nothing          # the same kernel's chi2 for draws, median model, truth
const FIT = let path = abspath_rel(SMRDATA)
    if !isfile(path)
        @printf("\nSNMR data fit: %s not found; the tab says so.\n", path)
        nothing
    else
        D = load(path)
        if haskey(D, "qgrid")                      # synthetic dataset
            tier = isempty(TIER) ? String(get(SN, "tier", "typical")) : TIER
            vk, sk = tier * "_V", tier * "_σ̂"
            (haskey(D, vk) && haskey(D, sk)) ||
                error("$path has no tier `$tier`; keys are $(sort(collect(keys(D))))")
            q, V, σ = Float64.(D["qgrid"]), Float64.(D[vk]), Float64.(D[sk])
            size(D["kernel"], 1) == NS ||
                error("kernel has $(size(D["kernel"],1)) depths, the ensemble has $NS")
            A = trapweights(D["kernel"], Float64.(D["kernel_dz"]))
            P = abs.(A * θ_smr)                    # nq x ndraws
            χ² = vec(sum(((V .- P) ./ σ) .^ 2, dims = 1))
            # TWO DIFFERENT QUESTIONS, and the page used to print only the
            # first while calling it "the stored kernel".
            #
            # D["kernel"] is the GENERATING kernel: the data were made on the
            # true conductivity. The draws were inverted under the kernel
            # Stage 2 built, which for a pooled run is the AEM median. Scoring
            # draws against a kernel they were not inverted with measures
            # KERNEL ERROR, not whether the posterior fits the data -- and it
            # is large: chi2/N about 84 on 3P where the posterior's own fit is
            # near 1. The same mistake made tools/sounding_convergence.jl
            # report 80 before it was fixed to score each draw under
            # sigma_kernel_used. Both numbers are now computed and labelled.
            χ²inv = let
                try
                    Cf = load(abspath_rel(SNMRF))
                    T  = load(abspath_rel(TRUTHF))
                    if haskey(Cf, "sigma_kernel_used") && haskey(Cf, "z_kernel_used")
                        σk = collect(Float64, Cf["sigma_kernel_used"])
                        zk = collect(Float64, Cf["z_kernel_used"])
                        zs = collect(Float64, Cf["zsmr"])
                        ct = SNMRForward.ConductivityModel(σk, diff(zk))
                        F  = SNMRForward.MRSForward_square(T["LOOP_SIDE"]/2, zs, q,
                                 deg2rad(T["INC_DEG"]), 0.0, T["BE_T"], ct)
                        Ai = trapweights(F.kernel, Float64.(F.dz))
                        Pi = abs.(Ai * θ_smr)
                        # the envelope Figure 5 draws, under the kernel the
                        # draws were INVERTED with. Through the generating
                        # kernel the same draws sit 26 sigma from the data --
                        # that is kernel error, not posterior misfit, and it
                        # is the number this page was fixed to stop printing.
                        global SNMR_ENV = (
                            lo = [pct(view(Pi,i,:),0.05) for i in 1:size(Pi,1)],
                            md = [pct(view(Pi,i,:),0.50) for i in 1:size(Pi,1)],
                            hi = [pct(view(Pi,i,:),0.95) for i in 1:size(Pi,1)])
                        v0 = abs.(Ai * Float64.(T["θ_smrgrid"]))
                        1e-8 < maximum(v0) < 1e-4 ||
                            error("rebuilt kernel gives V0 up to $(maximum(v0)) V -- not an SNMR amplitude")
                        # the caption's three numbers for this panel, all
                        # scored under the one kernel the panel draws, so they
                        # are comparable with each other.
                        global SNMR_INV = (
                            draws = sort(vec(sum(((V .- Pi) ./ σ) .^ 2, dims = 1))),
                            med = sum(((V .- abs.(Ai * snmr_p50)) ./ σ) .^ 2),
                            tru = NOTRUTH ? NaN : sum(((V .- v0) ./ σ) .^ 2))
                        vec(sum(((V .- Pi) ./ σ) .^ 2, dims = 1))
                    else
                        nothing
                    end
                catch e
                    @printf("  (could not rebuild the inversion kernel: %s)\n",
                            first(sprint(showerror, e), 90)); nothing
                end
            end
            @printf("\nSNMR data fit: %s, tier `%s`, %d gates\n", basename(path), tier, length(q))
            @printf("  signal %.0f-%.0f nV, noise %.2f-%.2f nV (%.2f-%.2f%% of signal)\n",
                    1e9minimum(V), 1e9maximum(V), 1e9minimum(σ), 1e9maximum(σ),
                    100minimum(σ ./ V), 100maximum(σ ./ V))
            @printf("  through the GENERATING kernel (measures KERNEL ERROR, not posterior fit):\n")
            @printf("    chi2/N p05 %.2f p50 %.2f p95 %.2f over N=%d\n",
                    pct(χ²,0.05)/length(q), pct(χ²,0.50)/length(q), pct(χ²,0.95)/length(q), length(q))
            if χ²inv !== nothing
                @printf("  through the kernel the draws were INVERTED with (the posterior's own fit):\n")
                @printf("    chi2/N p05 %.2f p50 %.2f p95 %.2f\n",
                        pct(χ²inv,0.05)/length(q), pct(χ²inv,0.50)/length(q), pct(χ²inv,0.95)/length(q))
            end
            C0GEN = NaN
            if haskey(D, "V0_clean")
                c0 = sum(((V .- Float64.(D["V0_clean"])) ./ σ) .^ 2) / length(q)
                C0GEN = c0
                @printf("  for reference, the generating model's own chi2/N = %.3f\n", c0)
            end
            # the median MODEL forwarded, which is not the median of the
            # forwarded draws: the first is one model's prediction, the second
            # is a percentile across predictions and corresponds to no model.
            Pmed  = abs.(A * snmr_p50)
            χ²med = sum(((V .- Pmed) ./ σ) .^ 2)
            Ptru  = haskey(D, "theta_truth") ? abs.(A * Float64.(D["theta_truth"])) :
                    (haskey(D, "V0_clean") ? Float64.(D["V0_clean"]) : nothing)
            @printf("  median SNMR model fits its data at chi2/N = %.3f\n", χ²med/length(q))
            (q = q, V = V, sig = σ, pmed = Pmed, chi2med = χ²med,
             ptrue = Ptru,
             p05 = [pct(view(P,i,:),0.05) for i in 1:length(q)],
             p50 = [pct(view(P,i,:),0.50) for i in 1:length(q)],
             p95 = [pct(view(P,i,:),0.95) for i in 1:length(q)],
             chi2tru_gen = C0GEN,
             chi2n = pct(χ², 0.50)/length(q),
             chi2n_inv = χ²inv === nothing ? NaN : pct(χ²inv, 0.50)/length(q),
             tier = tier, src = basename(path), haspred = true)
        elseif haskey(D, "q") && haskey(D, "phi")  # field sounding
            q, V, σ = Float64.(D["q"]), Float64.(D["phi"]), Float64.(D["sigma_hat"])
            @printf("\nSNMR data fit: %s (field shape), %d gates, no kernel stored\n",
                    basename(path), length(q))
            println("  measurements and noise drawn; the predicted envelope needs a kernel.")
            (q = q, V = V, sig = σ, p05 = Float64[], p50 = Float64[], p95 = Float64[],
             chi2n = NaN, tier = get(D, "sounding_id", ""), src = basename(path), haspred = false)
        else
            @printf("\nSNMR data fit: %s has neither (qgrid,<tier>_V) nor (q,phi); skipped\n",
                    basename(path))
            nothing
        end
    end
end

# ============================================ 3b. the AEM forward of each model
#
# WHY THIS IS HERE AND NOT A STORED FIELD. The gate saves models, not
# responses; nothing in the pipeline has ever written the predicted AEM decay
# for a gate model. So the page computes it, from the SAME Stage 0 artefact the
# gate solved against -- read out of the shard's own `stage0` key, not guessed
# -- and asserts that the chi2 it reconstructs equals the chi2 the gate
# recorded. If those disagree the page is showing a response to data the gate
# did not use, and it refuses rather than draw it.
#
# No inversion. One forward evaluation per model shown.
const AEMFIT = if isempty(GATEDIR)
    nothing
else
    st0 = let p0 = ""
        for dd in GATEDIRS, f in readdir(abspath_rel(dd))
            startswith(f, "shard_$(COL)_") && endswith(f, ".jld2") || continue
            d = load(joinpath(abspath_rel(dd), f))
            haskey(d, "stage0") && (p0 = String(d["stage0"]); break)
        end
        p0
    end
    st0 = arg("stage0", st0)
    if isempty(st0) || !isfile(abspath_rel(st0))
        @printf("\nAEM data fit: no Stage 0 artefact recorded in the shards (and --stage0 not given); the tab says so.\n")
        nothing
    else
        @printf("\nAEM data fit: forwarding every displayed model through %s\n", st0)
        A0 = load(abspath_rel(st0))
        SKi = HiQGA.transD_GP.SkyTEM1DInversion
        ρ0 = fill(100.0, length(A0["z"])); ρ0[A0["z"] .< 0] .= 1e12
        aemf = SKi.dBzdt(; timeslow=A0["times_low"], ramplow=A0["ramp_low"], zRxlow=A0["z_rx"],
            zTxlow=A0["z_tx"], timeshigh=A0["times_high"], ramphigh=A0["ramp_high"],
            zRxhigh=A0["z_rx"], zTxhigh=A0["z_tx"], rRx=A0["r_rx"], rTx=A0["r_tx"],
            z=copy(A0["z"]), ρ=copy(ρ0), lowpassfcs=A0["lowpass_fc"], calcjacobian=false)
        aemf.dlow=copy(A0["d_low"]); aemf.dhigh=copy(A0["d_high"])
        aemf.σlow=copy(A0["sigma_low"]); aemf.σhigh=copy(A0["sigma_high"])
        aemf.selectlow=copy(A0["select_low"]); aemf.selecthigh=copy(A0["select_high"])
        aemf.ndatalow=Int(A0["ndata_low"]); aemf.ndatahigh=Int(A0["ndata_high"])
        sgf = vcat(aemf.σlow[aemf.selectlow], aemf.σhigh[aemf.selecthigh])
        aemf.W = sparse(Diagonal(1 ./ sgf)); aemf.res = zeros(length(sgf))
        nlow = Int(A0["ndata_low"])
        obs = vcat(aemf.dlow[aemf.selectlow], aemf.dhigh[aemf.selecthigh])
        tlo = collect(Float64, A0["times_low"])[aemf.selectlow]
        thi = collect(Float64, A0["times_high"])[aemf.selecthigh]
        "forward one model: predicted data per selected gate, and chi2"
        function fwd(m)
            SKi.getresidual(aemf, collect(Float64, m))
            r = copy(aemf.res)
            (pred = obs .- r, resid = r ./ sgf, chi2 = sum((r ./ sgf) .^ 2))
        end
        # CHECK, not an assumption: the chi2 reconstructed here must equal the
        # chi2 the gate stored for the same model. A sign or ordering slip in
        # `getresidual` would otherwise draw a plausible, wrong decay.
        let c = sort(collect(keys(nodes)))[1], f = fwd(nodes[c].model)
            rel = abs(f.chi2 - nodes[c].chi2) / max(nodes[c].chi2, 1e-12)
            @printf("  check at C = %.4f S: gate stored chi2 %.4f, forward gives %.4f (%.2e relative)\n",
                    c, nodes[c].chi2, f.chi2, rel)
            rel < 1e-6 || error("""
            the forward here does not reproduce the gate's chi2 at C = $c
            ($(nodes[c].chi2) stored, $(f.chi2) recomputed). The page would be
            drawing a response to data the gate did not solve against.""")
        end
        trueresp = let t = AEMPOOL.truth
            t === nothing ? nothing : fwd(log10.(collect(Float64, t)))
        end
        # THE POOLED MEDIAN MODEL'S OWN RESPONSE. Figure 5 asks for the fit of
        # the median model; the gate models are a different question and the
        # percentiles of predicted data are a third. All three are distinct
        # and only this one answers "does the median model fit the data".
        # THE PREDICTED ENVELOPE, option 2. The median model misfits badly --
        # a percentile profile is not a posterior sample -- so a data-and-fit
        # figure built on it shows the inversion apparently failing. The
        # envelope forwards every stored DRAW and asks the question the figure
        # is for: do the data lie inside what the posterior predicts.
        DRAWCHI = Float64[]
        envlo, envhi, envmd = let
            dirs = [d for d in AEMDIRS if isdir(d)]
            P = Vector{Vector{Float64}}()
            for d in dirs
                f = joinpath(d, "aem_posterior.jld2"); isfile(f) || continue
                Q = load(f); haskey(Q, "σ_draws") || continue
                S = Q["σ_draws"]
                for j in axes(S, 2)
                    σd = collect(Float64, @view S[:, j])
                    length(σd) == length(aemf.ρ)-1 || continue
                    r = fwd(log10.(σd))
                    push!(P, r.pred); push!(DRAWCHI, r.chi2)
                end
            end
            if isempty(P)
                (nothing, nothing, nothing)
            else
                M = hcat(P...)
                ([quantile(view(M,i,:),0.05) for i in axes(M,1)],
                 [quantile(view(M,i,:),0.95) for i in axes(M,1)],
                 [quantile(view(M,i,:),0.50) for i in axes(M,1)])
            end
        end
        envlo === nothing ? @printf("  no stored AEM draws; the envelope is omitted\n") :
                            @printf("  predicted envelope over %d gates from the stored AEM draws\n", length(envlo))
        p50resp = fwd(log10.(collect(Float64, aem_p50)))
        @printf("  pooled median model fits the AEM data at chi2/N = %.3f\n",
                p50resp.chi2 / length(obs))
        (obs = obs, sig = sgf, tlow = tlo, thigh = thi, nlow = nlow,
         fwd = fwd, truth = trueresp, p50 = p50resp, n = length(obs),
         envlo = envlo, envhi = envhi, envmd = envmd, drawchi = DRAWCHI)
    end
end

# ---- the smoothest admissible model per node, when the store exists.
# Only the MIN-CHI2 model is kept by the gate drivers, and it is systematically
# the least smooth: both stores ran lams = [0.01, 0.1] and the winners sit at
# the low end. DECISIONS.md's plan for this figure wanted the smoothest model
# that still passes at each node, which needs new solves. Nothing is solved
# here -- the file is read if it is there and the toggle stays greyed if it is
# not. Accepted shape: the same as the gate stores (`models` plus `lt` or
# `conductance`).
# SMOOTHEST THAT FITS, from the saved ladder. Ruled 25 Nov 2026 after the
# 2Pv2 page drew the cover at C = 0.7449 S as two spikes near 1.5 S/m with
# 0.01-0.03 S/m between, against a truth of 0.25-0.53 S/m. That model is the
# lambda2 = 0.01 rung, whose chi2 of about 26 against N = 42 is below the
# number of data: it is fitting the noise, and showing it as "the model at
# this conductance" overstates what the data say.
#
# THE DEFINITION: the HIGHEST lambda2 rung whose chi2 is at or below the
# absolute threshold. The ladder runs 10, 1, 0.1, 0.01 and higher lambda2 is
# smoother, so this is the smoothest model that still fits. No new solves --
# every rung's model is already saved. Where no rung above 0.01 fits, the
# value is marked "fits only with a rough model" and keeps the 0.01 rung,
# which is the `fellback` flag the page already renders.
function smoothest_that_fits(ladder, tabs)
    d = Dict{Float64,NamedTuple}()
    rough = Float64[]
    for (C, rungs) in ladder
        fits = [l2 for (l2, v) in rungs if v.chi2 <= tabs]
        if isempty(fits)
            continue                     # nothing at this C fits at all
        end
        l2 = maximum(fits)
        v = rungs[l2]
        # A value whose ONLY saved rung is 0.01 is a bisection trial: the
        # bisector never saved the coarser rungs, so nothing is known about
        # whether a smoother model would fit. That is not the same as a
        # profile node where 10, 1 and 0.1 were all solved and all failed.
        # MARKED WHEN lambda2 = 10 DOES NOT FIT. Ruled 25 Nov 2026: the
        # paper leads with the smooth-model edge at lambda2 >= 10, so the two
        # regimes a reader must tell apart are "a smooth model fits here" and
        # "only a rougher one does". On 3P that boundary falls between
        # 0.284525 S, which fits at lambda2 = 10, and 0.358195 S, which needs
        # 0.1 -- and 0.358195 is the admissible end of the published edge.
        fb = l2 < 10.0
        fb && push!(rough, C)
        d[C] = (model = v.model, chi2 = v.chi2, fellback = fb, lambda2 = l2)
    end
    (d, sort(rough))
end

# --stage4 builds the same per-node ladder read_stage4() documents, so the
# smoothest-that-fits models come from it exactly as they do for --gatedir.
# Until 4 Dec 2026 this condition named only GATEDIR, so a page built from the
# workflow's own gate fell through to the gate_check store, found none, and
# greyed the toggle -- while printing "per-node rungs: 3 ... so the
# smoothest-that-fits toggle has something to choose from" two screens up.
const SMOOTH = if !isempty(GATEDIR) || !isempty(STAGE4F)
    d, rough = smoothest_that_fits(G.ladder, ndata + 3.84)
    @printf("\nSmoothest model that fits (highest lambda2 with chi2 <= %.2f), from the saved ladder\n",
            ndata + 3.84)
    @printf("  %d of %d conductances have a fitting rung\n", length(d), length(G.ladder))
    for c in sort(collect(keys(d)))
        v = d[c]
        @printf("    C = %8.4f S  lambda2 %6.2f  chi2 %8.3f%s\n", c, v.lambda2, v.chi2,
                v.fellback ? "   NEEDS A ROUGHER MODEL THAN lambda2 = 10" : "")
    end
    isempty(rough) || @printf("  needs a rougher model than lambda2 = 10 at %d values: %s\n", length(rough),
                              join([@sprintf("%.4f", c) for c in rough], ", "))
    d
elseif isfile(SMOOTHF)
    S = load(SMOOTHF)
    Cx = haskey(S, "conductance") ? S["conductance"] : (10 .^ S["lt"]) .* S["thick"]
    fb = haskey(S, "fellback") ? S["fellback"] : falses(length(Cx))
    ch = haskey(S, "chi2") ? S["chi2"] : fill(NaN, length(Cx))
    d = Dict{Float64,NamedTuple}()
    for i in eachindex(Cx)
        m = collect(Float64, S["models"][i])
        solved(m) || continue                       # rejected nodes carry no model
        d[round(Float64(Cx[i]), digits = 6)] =
            (model = m, chi2 = Float64(ch[i]), fellback = Bool(fb[i]))
    end
    nfb = count(v -> v.fellback, values(d))
    @printf("\nSmoothest models: %s, %d nodes, %d of them fell back to min-chi2\n",
            basename(SMOOTHF), length(d), nfb)
    for c in sort(collect(keys(d)))
        v = d[c]
        v.fellback && @printf("    fell back at C = %.4f S (chi2 %.3f)\n", c, v.chi2)
    end
    d
else
    @printf("\nNo smoothest-model store at %s; the toggle is greyed.\n", SMOOTHF)
    nothing
end

# ---- the Stage 2 depth limit. Stage 2 does not write one; see the report.
const DEPTHLIM = if !isempty(DLIM)
    v = tryparse(Float64, DLIM)
    if v !== nothing
        @printf("Stage 2 depth limit: %.1f m, given on the command line\n", v)
        (z = v, src = "--depthlimit")
    else
        f = abspath_rel(DLIM); D = load(f)
        k = findfirst(x -> occursin(r"depth_limit|depthlim"i, x), sort(collect(keys(D))))
        k === nothing && error("no depth-limit key in $f; keys are $(sort(collect(keys(D))))")
        kk = sort(collect(keys(D)))[k]
        @printf("Stage 2 depth limit: %.1f m, from %s[%s]\n", D[kk], basename(f), kk)
        (z = Float64(D[kk]), src = basename(f))
    end
else
    local has = haskey(SN, "depth_limit") || haskey(SN, "zlimit")
    if has
        z = Float64(haskey(SN, "depth_limit") ? SN["depth_limit"] : SN["zlimit"])
        @printf("Stage 2 depth limit: %.1f m, from %s\n", z, basename(SNMRF))
        (z = z, src = basename(SNMRF))
    else
        println("\nStage 2 depth limit: NOT STORED.")
        println("  $(basename(SNMRF)) carries no depth-limit key, and stage2_snmr.jl")
        println("  writes none. `depth_limit = \"min_detect_responding\"` is declared at")
        println("  config.toml:490 but the string does not appear in any .jl in this")
        println("  repository, so no stage computes it. Pass --depthlimit <metres|file>")
        println("  to draw one. The SNMR panel says so in plain view.")
        nothing
    end
end

# ---- sensitivity depth, if its store is there.
# Below it the profile is where the regularisation puts it, not where the data
# do, and a cell landing on a limit down there says nothing. Drawn so the
# bottom of the panel is not read as information. frac is a documented
# parameter and the store records which one was used; it is NOT re-chosen here.
const SENS = if isfile(SENSF)
    S = load(SENSF)
    @printf("\nSensitivity depth %.1f m at frac %.3g (%s), %d cells below\n",
            S["zsens"], S["frac"], basename(SENSF), S["ncells_below"])
    (z = Float64(S["zsens"]), frac = Float64(S["frac"]))
else
    @printf("\nNo sensitivity store at %s; the depth marker is omitted.\n", SENSF)
    nothing
end

# ---- petrophysics, READ FROM THE SETTINGS.
# mg_per_sm, the porosity range, the m range behind the lithology keyword and
# the clay ceiling all live in the config. None of them is written into this
# script or into the page: a reader who changes config.toml and rebuilds must
# see the page change, or the page is quoting numbers that are no longer the
# study's.
include(joinpath(ROOT, "src", "config.jl"))
const PET = try
    cfg = SiteConfig.resolve(CFGF)
    pr, ce = cfg["priors"], cfg["ceilings"]
    ml, mh = haskey(pr, "m_range") ? Tuple(Float64.(pr["m_range"])) :
             SiteConfig.LITHOLOGY_M[pr["m_lithology"]]
    @printf("\nPetrophysics from %s: mg_per_sm %.0f, theta %.2f-%.2f, m %.2f-%.2f\n",
            basename(CFGF), pr["mg_per_sm"], pr["porosity_range"]..., ml, mh)
    @printf("  clay ceiling %.1f x %.1f x (1 - theta/%.2f) S/m, clay prior %.0e-%.1f S/m\n",
            ce["sigma_clay_max"], ce["clay_c0"], ce["clay_phi_ref"], pr["clay"]["product"]...)
    (mgl = Float64(pr["mg_per_sm"]), phi = Float64.(pr["porosity_range"]), m = [ml, mh],
     scmax = Float64(ce["sigma_clay_max"]), c0 = Float64(ce["clay_c0"]),
     phiref = Float64(ce["clay_phi_ref"]), cp = Float64.(pr["clay"]["product"]),
     src = basename(CFGF))
catch e
    error("could not read petrophysics from $CFGF: $e\n" *
          "Pass --config <site toml>. Nothing is defaulted here on purpose.")
end

# ---- the TRUE clay term in the window, computed the robust way.
# NOT `sigma_clay .* clay`: in these truth files `sigma_clay` IS the clay term
# already, and multiplying it by the clay fraction again is the error that put
# conditions_table out by 5-16x (DECISIONS.md). Taken as the residual instead,
# sigma_bulk - sigma_w * theta_total^m, which is the relation Stage 5 uses.
const CLAYTRUE = NOTRUTH ? (term = NaN, frac = NaN, tds = NaN) :
                 let z = collect(Float64, TR["z"]),
                     k = findall(q -> WTOP <= q <= WBOT, collect(Float64, TR["z"]))
    m   = Float64(TR["m_archie"])
    σb  = mean(collect(Float64, TR["σ_bulk"])[k])
    wat = mean((collect(Float64, TR["σw"]) .* collect(Float64, TR["θ_total"]) .^ m)[k])
    frac = (σb - wat) / σb
    tds  = mean(collect(Float64, TR["σw"])[k]) * PET.mgl
    @printf("  true clay term in the window %.5f S/m, %.1f%% of sigma_bulk %.5f\n",
            σb - wat, 100frac, σb)
    @printf("  true pore water %.0f mg/L\n", tds)
    (term = σb - wat, frac = frac, sigb = σb, tds = tds)
end

# ============================================================ 4. the payload
rowmax(h) = [max(1, maximum(r)) for r in h]

"""Collapse `aem3P_b1e1 … aem3P_b1e4` to `aem3P_b1e1-e4`; leave anything else
alone. The provenance line has to name the folders and also has to stay one
line, and four near-identical names is mostly repetition."""
function collapse_names(ns)
    length(ns) < 2 && return join(ns, ", ")
    k = 0
    while k < minimum(length.(ns)) && all(n -> n[k+1] == ns[1][k+1], ns)
        k += 1
    end
    k < 4 ? join(ns, ", ") : ns[1] * "-" * ns[end][k+1:end]
end

gate_models = [nodes[c].model for c in Cs]
gate_chi2   = [nodes[c].chi2 for c in Cs]
gate_ob     = [onbound(nodes[c].model, mbounds) for c in Cs]

# ---- A SHORT-PRICED NODE CANNOT BE CALLED REJECTED -------------------------
#
# A node's chi2 here is the MINIMUM over the lambda^2 rungs that are on disk,
# and not every node has the same rungs. --lam2min runs only the smooth end,
# and two shards from 25 Nov 2026 -- shard_3S_conf3S and shard_2Sv2_conf2Sv2 --
# carry a SINGLE row at lambda2 = 10 while advertising ladder =
# [10, 1, 0.1, 0.01] and complete = true. Nothing in them said why, because
# uniform_gate.jl did not record lam2min; it does now.
#
# The smoothest rung is systematically the worst, so a short-priced node's
# chi2 is an UPPER BOUND on what the full ladder would reach. Comparing it
# against TABS and writing REJECTED is unsafe in the direction that narrows
# the band -- the same argument run_aem_profile.jl makes for cells pinned on a
# model bound, and the same three-state answer: adm, INDETERMINATE, rejected.
#
# A SHORT-PRICED NODE IS INDETERMINATE WHENEVER IT IS ABOVE THE THRESHOLD.
# No extrapolation. The first version of this rule measured how much the
# ladder buys on the column's full-ladder nodes, took the largest such drop,
# and only called a node indeterminate if subtracting that drop crossed the
# threshold. Running the two one-rung nodes down the full ladder showed that
# is NOT conservative:
#
#   3S   at 1.400 S  lambda2 10 -> 0.01:  50.82, 45.29, 40.21, ...
#                    the column's largest full-ladder drop was 21.23, and the
#                    node is admissible by lambda2 = 1 -- correctly called
#   2Sv2 at 6.400 S  lambda2 10 -> 1:     79.21, 52.07
#                    a drop of 27.1 already, against a column maximum of
#                    16.24. The extrapolated rule called this one "rejected,
#                    and the full ladder could not save it", which the ladder
#                    then went most of the way to disproving.
#
# The drop is largest near the edge, which is exactly where the short-priced
# nodes are, so a column-wide maximum understates it there. The honest
# statement is the weaker one: a chi2 from fewer rungs is an upper bound, and
# an upper bound above the threshold decides nothing. LADDER_WORTH is still
# measured and reported, because it says how much is at stake, but it is not
# used to rule anything out.
#
# EXCEPT where the gate itself already decided. uniform_gate.jl abandons a
# value as REJECTED-FAR when chi2 exceeds 2 x threshold and the last rung
# bought less than a factor of two, so those nodes are short BECAUSE they were
# hopeless, not for want of trying. Using rung count alone marked 3S's nodes
# at chi2 4953, 22203, 51168, 96283 and 142264 "indeterminate", which is
# absurd. The gate's own abandon level is the right line: above 2 x threshold
# a short price is still a rejection, below it a short price decides nothing.
# the cut-off itself comes back from classify_nodes as ST.farlev
include(joinpath(ROOT, "src", "gate_states.jl")); using .GateStates
nrungs      = [length(get(G.ladder, c, Dict())) for c in Cs]
smoothest   = [let r = get(G.ladder, c, Dict())
                   isempty(r) ? NaN : r[maximum(keys(r))].chi2
               end for c in Cs]
const LADDER_WORTH = ladder_worth(gate_chi2, nrungs, smoothest)
const ST    = classify_nodes(gate_chi2, nrungs, TABS)
const NFULL = ST.nfull
gate_short, gate_indet, gate_adm = ST.short, ST.indet, ST.adm

@printf("\n  ladder: %d rungs at most; it is worth up to %.2f chi2 on this column's\n",
        NFULL, LADDER_WORTH)
@printf("    full-ladder nodes (smoothest rung minus best)\n")
let ns = findall(gate_short)
    if isempty(ns)
        @printf("    every node priced on all %d rungs\n", NFULL)
    else
        @printf("    %d of %d nodes priced on FEWER rungs:\n", length(ns), length(Cs))
        for i in ns
            @printf("      C = %-10.4f %d of %d rungs  chi2 %-10.3f %s\n",
                    Cs[i], nrungs[i], NFULL, gate_chi2[i],
                    gate_adm[i]   ? "admissible on these rungs alone" :
                    gate_indet[i] ? "INDETERMINATE -- an upper bound between " *
                                    "$(round(TABS, digits=2)) and $(round(ST.farlev, digits=2)) " *
                                    "decides nothing; the ladder is worth up to " *
                                    "$(round(LADDER_WORTH, digits=2)) on this column" :
                                    "rejected -- above 2x threshold, which is the gate's " *
                                    "own REJECTED-FAR level")
        end
        nind = count(gate_indet)
        nind == 0 ||
            @printf("    %d INDETERMINATE node%s: the band's edge is NOT established there.\n",
                    nind, nind == 1 ? "" : "s")
    end
end

const Ctruth_fine = NOTRUTH ? NaN : truth_window_fine(TRUTHF, WTOP, WBOT)

function js_payload()
    io = IOBuffer()
    print(io, "const D={")
    print(io, "gen:", jstr(Dates.format(now(), "yyyy-mm-dd HH:MM")), ",")
    print(io, "win:[", jnum(WTOP), ",", jnum(WBOT), "],zmax:", jnum(ZMAX), ",")
    print(io, "thick:", jnum(thick), ",ndata:", ndata, ",")
    print(io, "tabs:", jnum(TABS), ",trel:", jnum(TREL), ",chiref:", jnum(CHIREF_USED),
          ",chibest:", jnum(CHIBEST), ",chirefstore:", jnum(chiref), ",")
    print(io, "mb:", jarr(mbounds), ",")
    # AEM
    print(io, "aem:{z:", jarr(zall), ",top:", jarr(celltop), ",bot:", jarr(cellbot),
          ",lo:", jnum(AEM_LO), ",hi:", jnum(AEM_HI), ",nb:", AEM_NB,
          ",h:[", join([jiarr(r) for r in aem_hist], ","), "]",
          ",rmax:", jiarr(rowmax(aem_hist)),
          ",p05:", jarr(aem_p05), ",p50:", jarr(aem_p50), ",p95:", jarr(aem_p95),
          # a field site has no truth: emit [] so the JS draws nothing, rather
          # than a vector of nothings that jnum cannot format
          ",truth:", jarr(σtruth_aem === nothing ? Float64[] : σtruth_aem),
          # BOTH of these were computed from AEMDIRS, the synthetic default,
          # even when --aemdraws supplied the AEM from one field file. So the
          # provenance line on every field page read "AEM aem3P_b1e1-4 x4",
          # naming four synthetic ensembles that contributed nothing. The
          # aem_dirs key below was added for exactly this reason and is used
          # only by the citation string; the line a reader sees was not fixed.
          ",ndraw:", size(σ_aem, 2),
          ",nens:", isempty(AEMDRAWS) ? length(AEMDIRS) : 1,
          ",src:", jstr(isempty(AEMDRAWS) ?
                        collapse_names(basename.(AEMDIRS)) :
                        basename(AEMDRAWS)), "},")
    # SNMR
    print(io, "snmr:{z:", jarr(zsmr),
          ",lo:", jnum(SNMR_LO), ",hi:", jnum(SNMR_HI), ",nb:", SNMR_NB,
          ",h:[", join([jiarr(r) for r in snmr_hist], ","), "]",
          ",rmax:", jiarr(rowmax(snmr_hist)),
          ",p05:", jarr(snmr_p05), ",p50:", jarr(snmr_p50), ",p95:", jarr(snmr_p95),
          ",truth:", jarr(θtrue_smr),
          ",ndraw:", size(θ_smr, 2), ",nens:", length(snmr_ens),
          ",src:", jstr(basename(SNMRF)), ",note:", jstr(SNMRNOTE),
          ",dlim:", DEPTHLIM === nothing ? "null" : jnum(DEPTHLIM.z), "},")
    # gate
    print(io, "gate:{C:", jarr(Cs), ",chi2:", jarr(gate_chi2),
          ",adm:[", join([x ? "1" : "0" for x in gate_adm], ","), "]",
          # three states, not two: a node priced on fewer lambda^2 rungs than
          # the rest has an upper-bound chi2, so "rejected" is not available
          ",short:[", join([x ? "1" : "0" for x in gate_short], ","), "]",
          ",indet:[", join([x ? "1" : "0" for x in gate_indet], ","), "]",
          ",ladderworth:", jnum(LADDER_WORTH), ",nfullrungs:", NFULL,
          ",best:", jnum(bestC),
          ",m:[", join([jarr(m) for m in gate_models], ","), "]",
          ",ob:[", join([jiarr(v .- 1) for v in gate_ob], ","), "]",
          ",ms:", SMOOTH === nothing ? "null" :
              string("[", join([haskey(SMOOTH, c) ? jarr(SMOOTH[c].model) : "null" for c in Cs], ","), "]"),
          ",mschi2:", SMOOTH === nothing ? "null" :
              string("[", join([haskey(SMOOTH, c) ? jnum(SMOOTH[c].chi2) : "null" for c in Cs], ","), "]"),
          ",fb:", SMOOTH === nothing ? "null" :
              string("[", join([haskey(SMOOTH, c) && SMOOTH[c].fellback ? "1" : "0" for c in Cs], ","), "]"),
          ",msn:", SMOOTH === nothing ? 0 : length(SMOOTH),
          # NAME WHAT WAS READ. This printed the --gate default, so every
          # uniform page claimed "profile_3P_sed.jld2 + edges_3P_sed2.jld2" --
          # two files it had not opened, on a page built from a run folder.
          # Name the run, not just the leaf: "validated/" alone does not say
          # WHICH run folder, and there is one per night.
          # A FIELD PAGE MUST NOT CITE SYNTHETIC SOURCES. --gatefile supplies
          # the gate, so GATEF is an untouched default here; printing it put
          # "profile_3P_sed.jld2 + edges_3P_sed2.jld2" on a Birrindudu and an
          # Upper Darling page.
          # --stage4 had no branch here either, so a page built from the
          # workflow's own gate still printed the --gate default and claimed
          # two 3P hand-run stores it had never opened.
          ",src:", jstr(!isempty(STAGE4F) ? basename(STAGE4F) :
                        !isempty(GATEFILE) ? basename(GATEFILE) :
                        isempty(GATEDIR) ? join(basename.(GATEF), " + ") :
                        string(join([joinpath(basename(dirname(rstrip(d, '/'))),
                                              basename(rstrip(d, '/'))) for d in GATEDIRS],
                                    " + "), " (uniform window)")),
          ",verified:", (hasproperty(G, :verified) ? (G.verified ? "true" : "false") : "null"),
          ",vnote:", jstr(hasproperty(G, :verify_note) ? String(G.verify_note) : ""),
          # the evidence behind the band, for the misfit-vs-conductance panel
          ",settled:", hasproperty(G, :settled) ? string("[", join([get(G.settled, c, true) ? "1" : "0" for c in Cs], ","), "]") : "null",
          ",capped:",  hasproperty(G, :capped)  ? string("[", join([get(G.capped,  c, false) ? "1" : "0" for c in Cs], ","), "]") : "null",
          ",rungs:", hasproperty(G, :rungs) && !isempty(G.rungs) ?
              string("{", join([string(jstr(k), ":", jarr(v)) for (k, v) in sort(collect(G.rungs), by = kv -> parse(Float64, kv[1]))], ","), "}") : "null",
          ",rungC:", hasproperty(G, :rung_C) ? jarr(G.rung_C) : "null",
          ",edges:", hasproperty(G, :edges) ?
              string("{lo:", jnum(G.edges.lo), ",hi:", jnum(G.edges.hi), ",lokind:", jstr(G.edges.lo_kind), ",hikind:", jstr(G.edges.hi_kind), "}") : "null",
          ",probes:", hasproperty(G, :probes) && !isempty(G.probes) ?
              string("[", join([string("{n:", p.n, ",C:", jnum(p.C), ",chi2:", jnum(p.chi2), ",capped:", p.capped ? "true" : "false", "}") for p in G.probes], ","), "]") : "null",
          ",rule:", jstr("smoothest rung with chi2 <= $(round(ndata + 3.84, digits=2))"),
          ",mslam:", SMOOTH === nothing ? "null" :
              string("[", join([haskey(SMOOTH, c) && haskey(SMOOTH[c], :lambda2) ?
                       jnum(SMOOTH[c].lambda2) : "null" for c in Cs], ","), "]"),
          "},")
    # BOTH: the truth on the inversion grid, which is what a model can represent,
    # and the truth on ITS OWN 0.25 m grid, which is the true window conductance.
    # They differ -- 0.2058 against 0.2063 on test one, 0.7435 against 0.6856 on
    # test two -- and a figure marking "the truth" must mark the latter.
    # AEM DATA FIT. One forward per model shown, plus the lowest-misfit
    # alternative and the true model. Stored per selected gate, in the gate
    # order the Stage 0 artefact uses: low moment first, then high.
    if AEMFIT !== nothing
        fsel = [AEMFIT.fwd(SMOOTH !== nothing && haskey(SMOOTH, c) ? SMOOTH[c].model :
                           nodes[c].model) for c in Cs]
        flow = [AEMFIT.fwd(nodes[c].model) for c in Cs]
        print(io, "aemfit:{obs:", jarr(AEMFIT.obs), ",sig:", jarr(AEMFIT.sig),
              ",tlow:", jarr(AEMFIT.tlow), ",thigh:", jarr(AEMFIT.thigh),
              ",nlow:", AEMFIT.nlow,
              ",pred:[", join([jarr(f.pred) for f in fsel], ","), "]",
              ",res:[", join([jarr(f.resid) for f in fsel], ","), "]",
              ",chi2:", jarr([f.chi2 for f in fsel]),
              ",predlow:[", join([jarr(f.pred) for f in flow], ","), "]",
              ",reslow:[", join([jarr(f.resid) for f in flow], ","), "]",
              ",chi2low:", jarr([f.chi2 for f in flow]),
              ",drawchi:", jarr(sort(AEMFIT.drawchi)),
              ",env:", AEMFIT.envlo === nothing ? "null" :
                  string("{lo:", jarr(AEMFIT.envlo), ",hi:", jarr(AEMFIT.envhi),
                         ",md:", jarr(AEMFIT.envmd), "}"),
              ",p50:{pred:", jarr(AEMFIT.p50.pred), ",res:", jarr(AEMFIT.p50.resid),
                     ",chi2:", jnum(AEMFIT.p50.chi2), "}",
              ",truth:", AEMFIT.truth === nothing ? "null" :
                  string("{pred:", jarr(AEMFIT.truth.pred), ",res:", jarr(AEMFIT.truth.resid),
                         ",chi2:", jnum(AEMFIT.truth.chi2), "}"),
              "},")
        @printf("  forwarded %d displayed models and %d lowest-misfit models\n",
                length(fsel), length(flow))
    else
        print(io, "aemfit:null,")
    end
    print(io, "truthC:", jnum(Ctruth_grid), ",truthC_fine:", jnum(Ctruth_fine), ",")
    print(io, "snmr_run:", jstr(basename(dirname(SNMRF))), ",")
    print(io, "noladder:", NOLADDER ? "true" : "false", ",")
    print(io, "col:", jstr(COL), ",")
    print(io, "colname:", jstr(COLNAME), ",")
    # --aemdraws supplies the AEM, so AEMDIRS is an untouched default and
    # printing it claimed the synthetic folders aem3P_b1e1-4.
    print(io, "aem_dirs:", jstr(isempty(AEMDRAWS) ? join(basename.(AEMDIRS), " ") :
                                basename(AEMDRAWS)), ",")
    print(io, "sens:", SENS === nothing ? "null" :
        string("{z:", jnum(SENS.z), ",frac:", jnum(SENS.frac), "}"), ",")
    # the page needs to know it is a field page, to flag a synthetic
    # petrophysics config in the provenance line
    print(io, "notruth:", NOTRUTH ? "true" : "false", ",")
    print(io, "pet:{mgl:", jnum(PET.mgl), ",phi:", jarr(PET.phi), ",m:", jarr(PET.m),
          ",scmax:", jnum(PET.scmax), ",c0:", jnum(PET.c0), ",phiref:", jnum(PET.phiref),
          ",cp:", jarr(PET.cp), ",src:", jstr(PET.src), "},")
    print(io, "claytrue:{term:", jnum(CLAYTRUE.term), ",frac:", jnum(CLAYTRUE.frac),
          ",tds:", jnum(CLAYTRUE.tds), "},")
    print(io, "fit:", FIT === nothing ? "null" : string(
        "{q:", jarr(FIT.q), ",V:", jarr(FIT.V), ",sig:", jarr(FIT.sig),
        ",p05:", jarr(FIT.p05), ",p50:", jarr(FIT.p50), ",p95:", jarr(FIT.p95),
        ",env:", SNMR_ENV === nothing ? "null" :
            string("{lo:", jarr(SNMR_ENV.lo), ",hi:", jarr(SNMR_ENV.hi),
                   ",md:", jarr(SNMR_ENV.md), "}"),
        ",pmed:", jarr(get(FIT, :pmed, Float64[])),
        ",chi2med:", jnum(get(FIT, :chi2med, NaN)),
        ",ptrue:", (get(FIT, :ptrue, nothing) === nothing ? "null" : jarr(FIT.ptrue)),
        ",chi2n:", jnum(FIT.chi2n),
        ",chi2tru_gen:", jnum(get(FIT, :chi2tru_gen, NaN)),
        # chi2n is the GENERATING-kernel number, which measures kernel error.
        # chi2n_inv scores each draw under the kernel it was inverted with and
        # is the posterior's own fit; the panel shows that one.
        ",chi2n_inv:", jnum(get(FIT, :chi2n_inv, NaN)),
        ",inv:", SNMR_INV === nothing ? "null" :
            string("{draws:", jarr(SNMR_INV.draws), ",med:", jnum(SNMR_INV.med),
                   ",tru:", jnum(SNMR_INV.tru), "}"),
        ",tier:", jstr(FIT.tier),
        ",src:", jstr(FIT.src), ",haspred:", FIT.haspred ? "true" : "false", "}"))
    print(io, "};")
    String(take!(io))
end

"""
ONE DATA SOURCE. The payload the page embeds is also written to
report_<column>.json, and the page embeds THAT STRING -- not a second
serialisation of the same numbers. The figures read the JSON, so a figure and
the page cannot disagree about what the data are: there is one serialiser and
two consumers.

js_payload emits a JavaScript object literal with bare keys, which is not JSON.
The keys are quoted here by a transformation on the generated string, which is
safe because every string VALUE in the payload is already JSON-quoted and none
contains the `,identifier:` or `{identifier:` shape the pattern matches. That is
not left to argument: the result is parsed back before anything is written, and
the run stops if it is not valid JSON.
"""
function json_payload()
    js = js_payload()
    body = js[findfirst("{", js)[1]:end]          # drop the `const D=` prefix
    body = rstrip(rstrip(body), ';')              # and the statement's semicolon
    j = replace(body, r"([{,])([A-Za-z_][A-Za-z0-9_]*):" => s"\1\"\2\":")
    j
end

# ============================================================== 5. the page
const PAGE = raw"""
<title>__PAGETITLE__</title>
<style>
.unver{margin:10px 0;padding:10px 12px;border:2px solid #b00;border-radius:4px;
       background:#fff4f4;color:#700;font-size:13px;line-height:1.45}
.unver code{background:#ffe8e8;padding:0 3px;border-radius:2px}
/* FIGURE MODE, ?fig=depth. The paper's figures are drawn by THIS code, so a
   figure and the page cannot differ in look: same dark ground, same inferno
   with its square-root per-depth scaling, same smooth percentile curves, same
   white haloed truth, same cyan selection and amber best fit, same faint
   admissible fan, same window and sensitivity lines. The mode only HIDES
   chrome -- header, misfit strip, sliders, buttons, table -- and fixes the
   depth axis. It changes no drawing code. */
body.figmode{background:#0b0d10;margin:0}
body.figmode .head,
body.figmode .chiw,
body.figmode .ctl,
body.figmode #rowbtns,
body.figmode #say,
body.figmode #ta{display:none !important}
body.figmode .app{padding:10px 12px 6px 12px;max-width:none}
body.figmode .strip{margin-top:2px;grid-template-columns:1fr !important}
body.figmode .box{border:none;background:none;padding:0;box-shadow:none}
body.figmode #rowkey{justify-content:center;padding:2px 0 0 0}
body.figmode .panels{gap:10px;
  /* the page collapses to one column below 900 px; a figure is always three
     across, whatever width it is rendered at */
  grid-template-columns:repeat(3,1fr) !important;min-height:0}
body.figmode .tab:not(.on){display:none}          /* no tab control in print */
/* ?fig=aemfit shows the data fit alone, across the full width. */
body.figmode.onlyfit .panels{grid-template-columns:1fr !important}
body.figmode.onlyfit .pan:nth-child(1),
body.figmode.onlyfit .pan:nth-child(2){display:none !important}
body.figmode.onlyfit .cw{height:420px;min-height:420px}
body.figmode .tabs{border:none}
body.figmode .tab.on{border-bottom-color:transparent;color:var(--ink)}
/* 5. panel letters and the column name, drawn by CSS so no canvas code moves */
body.figmode .pan{position:relative}
body.figmode .pan::before{content:attr(data-letter);position:absolute;left:9px;top:6px;
  font-weight:700;font-size:12px;color:var(--ink);z-index:3}
body.figmode .pt{padding-left:26px}
body.figmode #colname{display:block;font-weight:700;font-size:12.5px;
  color:var(--ink);padding:0 0 4px 2px}
#colname{display:none}
/* NOT .prov. That class carries flex:1 1 320px for .head, which is a flex
   ROW where 320px is a width; .app is a flex COLUMN, so the same rule made a
   320 px tall band above the panels. Its own rule, and gone entirely when
   empty so it costs no height and no flex gap at rest. */
#zoomnote{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:10.5px;
  color:var(--mute);flex:0 0 auto;margin:-4px 0 0 0}
#zoomnote:empty{display:none}
body.figmode #zoomnote{display:none !important}
body.figmode .pan{min-height:0}
:root{
  --bg:#f1f4f4;--panel:#fff;--ink:#16262b;--soft:#4a5f65;--mute:#7b9095;
  --rule:#ccd8d8;--line:#9fb3b3;--acc:#0d6a68;--acc2:#1d7fa8;--hot:#b4502f;
  --warn:#8a5a0c;--warnbg:#f7edd8;--grid:#e3eaea;color-scheme:light;
}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){
  --bg:#0d1517;--panel:#162023;--ink:#e3ebea;--soft:#aec0c0;--mute:#8098a0;
  --rule:#2a393d;--line:#4a6066;--acc:#51b5ad;--acc2:#58a9d0;--hot:#dd7d60;
  --warn:#dcae57;--warnbg:#2a2314;--grid:#223034;color-scheme:dark;}}
:root[data-theme="dark"]{
  --bg:#0d1517;--panel:#162023;--ink:#e3ebea;--soft:#aec0c0;--mute:#8098a0;
  --rule:#2a393d;--line:#4a6066;--acc:#51b5ad;--acc2:#58a9d0;--hot:#dd7d60;
  --warn:#dcae57;--warnbg:#2a2314;--grid:#223034;color-scheme:dark;}
[hidden]{display:none!important}
img{max-width:100%}
html,body{height:100%}
body{background:var(--bg);color:var(--ink);margin:0;
  font:13px/1.45 ui-sans-serif,system-ui,-apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
  -webkit-font-smoothing:antialiased}
.app{display:flex;flex-direction:column;min-height:100%;padding:12px 16px 18px;box-sizing:border-box;gap:10px}
h1{font-size:15px;font-weight:650;letter-spacing:-.01em;margin:0}
.head{display:flex;flex-wrap:wrap;align-items:baseline;gap:6px 16px}
.prov{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:10.5px;color:var(--mute);
  line-height:1.5;word-break:break-word;flex:1 1 320px;min-width:0}
.flag{color:var(--warn);background:var(--warnbg);padding:1px 5px;border-radius:3px;font-weight:600}
.panels{display:grid;grid-template-columns:repeat(3,1fr);gap:10px;flex:1 1 auto;min-height:330px}
.pan{background:var(--panel);border:1px solid var(--rule);border-radius:4px;
  display:flex;flex-direction:column;min-width:0;overflow:hidden}
.pt{font-size:11.5px;font-weight:650;padding:7px 10px 0;color:var(--ink);
  display:flex;justify-content:space-between;align-items:baseline;gap:8px}
.pt em{font-style:normal;font-weight:400;font-size:10px;color:var(--mute);
  font-family:ui-monospace,Menlo,Consolas,monospace}
.tabs{display:inline-flex;gap:2px}
.tab{font:inherit;font-size:11.5px;font-weight:600;color:var(--mute);background:none;
  border:none;border-bottom:2px solid transparent;padding:0 2px 2px;cursor:pointer}
.tab.on{color:var(--ink);border-bottom-color:var(--acc)}
.tab:focus-visible{outline:2px solid var(--acc);outline-offset:2px}
.cw{flex:1 1 auto;position:relative;min-height:0}
canvas{position:absolute;inset:0;width:100%;height:100%;display:block}
.strip{display:grid;grid-template-columns:minmax(260px,1.05fr) minmax(300px,1.35fr);
  gap:10px;align-items:stretch}
.box{background:var(--panel);border:1px solid var(--rule);border-radius:4px;padding:9px 11px;
  display:flex;flex-direction:column;gap:7px;min-width:0}
.chiw{position:relative;height:124px;min-height:124px}
.ctl{display:flex;align-items:center;gap:9px;font-size:11px;color:var(--soft)}
.ctl label{white-space:nowrap;font-size:10.5px;color:var(--mute);min-width:88px}
.segs{display:inline-flex;border:1px solid var(--rule);border-radius:4px;overflow:hidden}
.segs .seg{border:none;border-radius:0;margin:0}
.segs .seg + .seg{border-left:1px solid var(--rule)}
.segs .seg.on{background:var(--acc);color:#04131c;font-weight:600}
.expgrp{display:inline-flex;align-items:center;gap:6px}
.expgrp select{font:inherit;font-size:11px;background:var(--panel);color:var(--ink);
  border:1px solid var(--rule);border-radius:3px;padding:2px 4px}
.expgrp .capl{font-size:10.5px;color:var(--mute);display:inline-flex;align-items:center;gap:3px}
.ctl output{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:11px;color:var(--ink);
  min-width:66px;text-align:right;font-variant-numeric:tabular-nums}
input[type=range]{flex:1 1 auto;min-width:60px;accent-color:var(--acc);height:18px;margin:0}
/* THE CONDUCTANCE SLIDER SITS ON THE MISFIT PANEL'S OWN AXIS. drawChi() uses
   x0 = 40 and x1 = w - 8 in CSS pixels, and .chiw and this row are siblings in
   the same .box, so they share a content width: insetting the row by those
   amounts puts the track over the axis exactly. A range input's thumb CENTRE
   at the extremes is half a thumb inside the element, so the element is
   widened by half a thumb at each end and the thumb centre -- which is what
   the eye reads against the axis -- lands on x0 and x1. The thumb is sized
   here so that compensation is a known number rather than a browser default. */
.ctl.cond{display:block;position:relative}
.ctl.cond .condhead{display:flex;align-items:baseline;justify-content:space-between;
  margin:0 8px 2px 40px}
.ctl.cond label{min-width:0}
.ctl.cond input[type=range]{display:block;width:auto;flex:none;
  margin-left:33px;margin-right:1px}            /* 40 - 7, 8 - 7 */
.ctl.cond input[type=range]::-webkit-slider-thumb{-webkit-appearance:none;appearance:none;
  width:14px;height:14px;border-radius:50%;background:var(--acc);border:none}
.ctl.cond input[type=range]::-moz-range-thumb{
  width:14px;height:14px;border-radius:50%;background:var(--acc);border:none}
/* FIXED layout, explicit column widths and tabular figures: the numbers
   change on every slider step and nothing may move when they do. */
#say{width:100%;table-layout:fixed;border-collapse:collapse;font-size:12px}
#say col.k{width:34%} #say col.v{width:36%} #say col.t{width:30%}
#say th{font-size:10px;font-weight:600;letter-spacing:.06em;text-transform:uppercase;
  color:var(--mute);text-align:right;padding:0 0 3px;border-bottom:1px solid var(--rule)}
#say th.k{text-align:left}
#say td{padding:3px 0;border-bottom:1px solid var(--rule);vertical-align:baseline}
#say td.k{color:var(--mute);font-size:11px}
#say td.v,#say td.t{text-align:right;font-variant-numeric:tabular-nums;
  font-family:ui-monospace,Menlo,Consolas,monospace;white-space:nowrap;overflow:hidden;
  text-overflow:ellipsis}
#say td.v{color:var(--ink);font-weight:600}
#say td.t{color:var(--soft)}
#say td.v em{font-style:normal;font-weight:400;color:var(--mute);font-size:10.5px}
#say tr:last-child td{border-bottom:none}
.btn{font:inherit;font-size:11px;padding:4px 10px;border-radius:3px;cursor:pointer;
  border:1px solid var(--line);background:var(--panel);color:var(--ink)}
.btn:hover{border-color:var(--acc);color:var(--acc)}
.btn:focus-visible{outline:2px solid var(--acc);outline-offset:1px}
.btn[disabled]{opacity:.45;cursor:not-allowed;border-style:dashed}
.btn[disabled]:hover{border-color:var(--line);color:var(--ink)}
.seg{min-width:120px;text-align:left}
.hint{font-size:10px;color:var(--mute);font-family:ui-monospace,Menlo,Consolas,monospace}
.row{display:flex;gap:8px;align-items:center;flex-wrap:wrap}
textarea{width:100%;box-sizing:border-box;height:72px;font-family:ui-monospace,Menlo,Consolas,monospace;
  font-size:10px;background:var(--bg);color:var(--ink);border:1px solid var(--rule);
  border-radius:3px;padding:5px;resize:vertical}
.key{display:flex;flex-wrap:wrap;gap:3px 12px;font-size:10px;color:var(--mute);
  font-family:ui-monospace,Menlo,Consolas,monospace}
.key i{display:inline-block;width:13px;height:2.5px;vertical-align:middle;margin-right:4px;border-radius:2px}
@media (max-width:860px){
  .panels{grid-template-columns:1fr;min-height:0}
  .cw{height:260px}
  .strip{grid-template-columns:1fr}
}
</style>

<div class="app">
  <div class="head">
    <h1 id="h1">__PAGETITLE__ &mdash; conductivity, water content, gate models</h1>
    <div class="prov" id="prov"></div>
  </div>
__BANNER__

  <div id="colname"></div>
  <div id="zoomnote"></div>
  <div class="panels">
    <div class="pan">
      <div class="pt"><span>Conductivity, AEM ensemble</span><em id="n1"></em></div>
      <div class="cw"><canvas id="c1"></canvas></div>
    </div>
    <div class="pan">
      <div class="pt">
        <span class="tabs"><button class="tab on" id="t2a">Water content, SNMR ensemble</button><button class="tab" id="t2b">Data fit</button></span>
        <em id="n2"></em>
      </div>
      <div class="cw"><canvas id="c2"></canvas></div>
    </div>
    <div class="pan">
      <div class="pt">
        <span class="tabs"><button class="tab on" id="t3a">Conductivity, gate models</button><button class="tab" id="t3b">Data fit</button></span>
        <em id="n3"></em>
      </div>
      <div class="cw"><canvas id="c3"></canvas></div>
    </div>
  </div>

  <div class="strip">
    <div class="box">
      <div class="chiw"><canvas id="c4"></canvas></div>
      <div class="ctl cond">
        <div class="condhead"><label for="sC">window conductance</label><output id="oC"></output></div>
        <input type="range" id="sC" min="0" max="1000" step="1" value="0">
      </div>
      <div class="ctl">
        <label>model shown</label>
        <span class="segs">
          <button class="btn seg on" id="bMs" aria-pressed="true">smoothest that fits</button>
          <button class="btn seg" id="bMl" aria-pressed="false">lowest misfit</button>
        </span>
        <span class="hint" id="hM"></span>
      </div>
    </div>
    <div class="box">
      <table id="say"><tbody></tbody></table>
      <div class="ctl">
        <label for="sP">porosity &theta;</label>
        <input type="range" id="sP" min="0.25" max="0.40" step="0.005" value="0.325">
        <output id="oP"></output>
      </div>
      <div class="ctl">
        <label for="sM">exponent m</label>
        <input type="range" id="sM" min="1.5" max="1.9" step="0.01" value="1.7">
        <output id="oM"></output>
      </div>
      <!-- THREE SLIDERS, ONE QUANTITY. Only the PRODUCT sigma_clay x fraction
           enters sigma_bulk, which is why [priors.clay] places its prior on
           the product and not on the two separately -- the note there records
           that splitting them put 98.1% of the mass on 3P in physically
           impossible territory. These are a WHAT-IF, not an inference: they
           let a reader ask "if this were smectite at 10% by volume, where
           does the ceiling land". Moving any one moves the dependent third. -->
      <div class="ctl">
        <label for="sCS" title="indicative only, and the data cannot separate this from the fraction: sand &lt;0.01 | silt 0.01-0.1 | kaolinite 0.1-0.3 | illite 0.3-1 | smectite 1-2 S/m">clay &sigma; <span class="hint">?</span></label>
        <input type="range" id="sCS" min="-2" max="0.301" step="0.01" value="-0.3">
        <output id="oCS"></output>
      </div>
      <div class="ctl">
        <label for="sCF">clay fraction</label>
        <input type="range" id="sCF" min="0" max="50" step="0.5" value="0">
        <output id="oCF"></output>
      </div>
      <div class="ctl">
        <label for="sK">clay carries</label>
        <input type="range" id="sK" min="0" max="95" step="1" value="0">
        <output id="oK"></output>
      </div>
      <div class="row" id="rowbtns">
        <button class="btn" id="bC">Export CSV</button>
        <span class="expgrp">
          <select id="fV" title="which figure">
            <option value="depth">depth, three panels</option>
            <option value="datafit">data fit</option>
            <option value="misfit">misfit curve</option>
          </select>
          <select id="fT" title="ground"><option value="dark">dark</option><option value="light">light</option></select>
          <select id="fF" title="format"><option value="png">PNG 600 dpi</option><option value="svg">SVG vector</option><option value="both">both</option></select>
          <label class="capl"><input type="checkbox" id="fCap" checked> caption</label>
          <button class="btn" id="bF">Export figure</button>
        </span>
        <button class="btn" id="bS" hidden>Select all</button>
      </div>
      <div class="row" id="rowkey"><span class="key" id="key"></span></div>
      <textarea id="ta" hidden readonly aria-label="CSV"></textarea>
    </div>
  </div>
</div>
"""

# THE SVG RECORDER LIVES IN tools/figexport_svgctx.js, so this page and the
# Birrindudu page record SVG with one implementation rather than two that
# drift. SCRIPT is a raw string, so it is spliced rather than interpolated.
const SVGCTX = read(joinpath(HERE, "figexport_svgctx.js"), String)
const SCRIPT = raw"""
<script>
(function(){
// FIGURE MODE. ?fig=depth hides the chrome and fixes the depth axis at 70 m;
// the selected gate model becomes the node nearest the CENTRE of the admissible
// range, which is what the paper's panel shows. Nothing else changes.
const FIGMODE = new URLSearchParams(location.search).get('fig');
if(FIGMODE){
  document.body.classList.add('figmode');
  // headless Chrome reports a LIGHT colour scheme, so the dark palette has to
  // be asked for rather than inherited: a figure is always on the dark ground.
  document.documentElement.setAttribute('data-theme','dark');
  const zq = new URLSearchParams(location.search).get('zmax');
  if(zq) D.zmax = parseFloat(zq);
  if(FIGMODE==='aemfit') document.body.classList.add('onlyfit');
}
// During an offscreen export the drawing code must behave exactly as it does
// in URL figure mode -- no hover veil, no "not stored" notes, no page-only
// shading -- so these flags stand in for FIGMODE while the export runs.
let FIGEXPORT=false, FIG3OVERRIDE=false;
const FIGLIKE = () => !!FIGMODE || FIGEXPORT;
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
// NULL-SAFE. A field page has no truth, so truthC, the true water content and
// the sensitivity depth all come through as null; the first F(null) threw at
// load and left every canvas blank while the data sat in the payload intact.
// An em dash is the honest rendering of "this site has no such number".
const F = (x,n) => (x===null||x===undefined||(typeof x==='number'&&!isFinite(x)))
                   ? '\u2014' : Number(x).toFixed(n===undefined?3:n);
const clamp=(a,b,c)=>Math.max(b,Math.min(c,a));

// ---- depth grids -> cell edges
const aemTop = D.aem.top.slice();
const aemBot = D.aem.bot.slice();
const smrEdge = (()=>{const z=D.snmr.z, e=[Math.max(0,z[0]-(z[1]-z[0])/2)];
  for(let i=0;i<z.length-1;i++) e.push((z[i]+z[i+1])/2);
  e.push(z[z.length-1]+(z[z.length-1]-z[z.length-2])/2); return e;})();

// PADDING FOLLOWS THE FONT. At the 7 pt floor the fonts are 1.55x the page's,
// and the tick labels then ran into the axis title along the bottom. The
// margins scale with them.
const PAD0={l:42,r:10,t:10,b:30};
const PAD={get l(){return PAD0.l*(0.55+0.45*FONTSCALE);},
           get r(){return PAD0.r;},
           get t(){return PAD0.t;},
           get b(){return PAD0.b*FONTSCALE;}};

// ---- inferno, the matplotlib ramp, as 9 stops linearly interpolated.
// Density is drawn as an image on its own dark ground rather than as ink on
// the page, so the panel reads the same in either theme and the overlay lines
// have one background to be legible against instead of two.
const INFERNO=[[0,0,4],[31,12,72],[85,15,109],[136,34,106],[186,54,85],
               [227,89,51],[249,142,9],[249,212,45],[252,255,164]];
function ramp(t){
  t=Math.max(0,Math.min(1,t));
  const u=t*(INFERNO.length-1), i=Math.min(INFERNO.length-2,Math.floor(u)), f=u-i;
  const a=INFERNO[i], b=INFERNO[i+1];
  return 'rgb('+Math.round(a[0]+(b[0]-a[0])*f)+','+Math.round(a[1]+(b[1]-a[1])*f)+','
               +Math.round(a[2]+(b[2]-a[2])*f)+')';
}
// LIGHT MODE CHANGES THE PANELS, not just the margin. The ground becomes
// white, the density ramp runs white (zero) to dark (dense), the grid is a
// faint dark, the truth is black and the percentile lines take a strong
// colour that survives on pale. Inferno on white would be unreadable and a
// white truth line invisible.
const isLight = () => document.documentElement.getAttribute('data-theme')==='light';
// white -> pale blue -> slate -> near-black: sequential, light = sparse
const MAKO=[[255,255,255],[222,235,244],[168,205,226],[105,168,201],
            [54,124,170],[31,82,130],[22,46,85],[12,20,36]];
function rampL(t){
  t=Math.max(0,Math.min(1,t));
  const u=t*(MAKO.length-1), i=Math.min(MAKO.length-2,Math.floor(u)), f=u-i;
  const a=MAKO[i], b=MAKO[i+1];
  return 'rgb('+Math.round(a[0]+(b[0]-a[0])*f)+','+Math.round(a[1]+(b[1]-a[1])*f)+','
               +Math.round(a[2]+(b[2]-a[2])*f)+')';
}
const rampT = t => isLight() ? rampL(t) : ramp(t);
const GROUNDC = () => isLight() ? '#ffffff' : ramp(0);
// FONT SIZE. The figure is 1063 CSS px across 180 mm, so one mm is 5.906 px
// and 7 pt -- the floor in the brief -- is 14.6 px. The page's own 9 to 10.5
// px would print at 4.3 to 5.1 pt. FS scales every font in export only; on
// screen the page is unchanged.
let FONTSCALE=1;
const FS = px => (px*FONTSCALE).toFixed(1);
// Inferno runs black -> purple -> red -> orange -> near-white yellow, so the
// overlays are cold hues the ramp never reaches, and the truth carries a dark
// halo: the p50 sits exactly where density peaks, which is the palest part of
// the ramp, and a plain white line would disappear into it.
//   white  the true model, in every panel
  //   cyan   the ENSEMBLE -- p50 and the p05/p95 pair, and nothing else
  //   green  the selected gate model. It had been cyan too, which read as a
  //          third percentile line: one model forced to a conductance is not
  //          a posterior summary and must not share the ensemble's colour.
//   amber  the lowest-misfit model, a reference and nothing else
//   green  a cell resting on a stated limit
// Resolved per draw, not once at load, because a single page exports both
// themes. The percentile pair is the SAME colour as the median, dashed, so
// the three read as one family.
// shared with drawGate's highlights so the key cannot disagree with the lines
const HLCOL = () => isLight()
  ? {lo:'#b45309', near:'#15803d', hi:'#a21caf'}
  : {lo:'#fbbf24', near:'#4ade80', hi:'#f472b6'};
const PAL = () => isLight()
  ? {p50:'#0b5d8a', ptl:'#0b5d8a', tru:'#000000', grid:'rgba(16,38,58,.18)',
     fam:'rgba(90,110,130,.38)', lim:'#102a3a', faint:'rgba(16,38,58,.30)'}
  : {p50:'#00e5ff', ptl:'rgba(0,229,255,.85)', tru:'#ffffff', grid:'rgba(255,255,255,.13)',
     fam:'rgba(255,255,255,.22)', lim:'#ffffff', faint:'rgba(255,255,255,.22)'};
const C_P50_='#00e5ff', C_PTL_='rgba(0,229,255,.72)', C_TRUE_='#ffffff',
      C_FAINT_='rgba(255,255,255,.22)',
        // The admissible family is CONTEXT, not lines to read one by one. 17
        // strokes at 20% opacity accumulate to near-white where they overlap,
        // which is why it still competed with the truth; 12% and a thinner
        // line keep the eye on the truth and the selected model.
        C_FAM_='rgba(255,255,255,.12)', C_BEST='#ffb703',
      C_SEL='#4ade80', C_LIM_='#ffffff', C_GRID_='rgba(255,255,255,.13)',
      // magenta: a node where no smoother model fits, so the min-chi2 model
      // stands. Kept well away from amber, which is the lowest-misfit
      // reference and would otherwise be confused with it in this panel.
      C_FB='#f25fd0', C_FB_FAINT='rgba(242,95,208,.26)',
      C_HALO='rgba(0,0,0,.6)';

// setup() takes either a canvas ELEMENT, as the page does, or an explicit
// {g,w,h} TARGET, which is how the figure export draws the same panels into a
// region of one large offscreen canvas. In the target case the transform is
// left alone -- the caller has already translated and scaled -- and nothing is
// cleared, because the export has filled the whole ground once and a
// clearRect here would punch a transparent hole through it.
function setup(t){
  if(t && t.g) return {g:t.g, w:t.w, h:t.h};
  const r=t.getBoundingClientRect(), d=window.devicePixelRatio||1;
  t.width=Math.max(1,Math.round(r.width*d)); t.height=Math.max(1,Math.round(r.height*d));
  const g=t.getContext('2d'); g.setTransform(d,0,0,d,0,0);
  g.clearRect(0,0,r.width,r.height);
  return {g,w:r.width,h:r.height};
}
// axis furniture sits on the PAGE and is themed; the plot interior is the
// plasma ground and everything drawn inside it is light
function frame(g,w,h,xlab,xticks,xof,ylab){
  const x0=PAD.l,x1=w-PAD.r,y0=PAD.t,y1=h-PAD.b;
  g.fillStyle=GROUNDC(); g.fillRect(x0,y0,x1-x0,y1-y0);
  g.font=FS(9.5)+'px ui-monospace,monospace';
  g.strokeStyle=PAL().grid; g.lineWidth=1;
  for(const t of xticks){const X=xof(t); if(X<x0+1||X>x1-1) continue;
    g.beginPath(); g.moveTo(X,y0); g.lineTo(X,y1); g.stroke();}
  // the tick interval follows the VISIBLE span, not the full column, so a
  // zoomed view does not end up with one gridline or two hundred
  const sp=ZV.z1-ZV.z0;
  const step = sp<=6?1:(sp<=15?2:(sp<=30?5:(sp<=60?10:20)));
  const d0=Math.ceil(ZV.z0/step)*step;
  for(let d=d0; d<=ZV.z1; d+=step){
    const Y=y0+((d-ZV.z0)/sp)*(y1-y0);
    if(Y<=y0+0.5||Y>=y1-0.5) continue;
    g.beginPath(); g.moveTo(x0,Y); g.lineTo(x1,Y); g.stroke();}
  g.fillStyle=css('--mute'); g.textAlign='center'; g.textBaseline='top';
  for(const t of xticks){const X=xof(t); if(X<x0-1||X>x1+1) continue;
    g.fillText(String(t.lab!==undefined?t.lab:t.v),X,y1+4*FONTSCALE);}
  g.textAlign='right'; g.textBaseline='middle';
  for(let d=d0; d<=ZV.z1+1e-9; d+=step){
    const Y=y0+((d-ZV.z0)/sp)*(y1-y0);
    g.fillText(String(Math.round(d*100)/100),x0-5,Y);}
  g.save(); g.translate(11,(y0+y1)/2); g.rotate(-Math.PI/2);
  g.textAlign='center'; g.textBaseline='middle'; g.fillText(ylab,0,0); g.restore();
  g.strokeStyle=css('--line'); g.lineWidth=1; g.strokeRect(x0,y0,x1-x0,y1-y0);
  g.fillStyle=css('--mute'); g.textAlign='right'; g.textBaseline='top';
  g.fillText(xlab,x1,y1+17*FONTSCALE);
  return {x0,x1,y0,y1};
}
// ONE DEPTH VIEW, SHARED BY ALL THREE PANELS. The page's claim is that the
// three panels sit on a common depth axis, so zooming one must zoom all of
// them or the claim stops being true on screen. ZV is that axis; it starts at
// the full column and ?zmax= still sets the full extent.
const ZV={z0:0, z1:D.zmax};
const zvSpan = () => ZV.z1-ZV.z0;
const yOf=(A,d)=>A.y0+((clamp(d,ZV.z0,ZV.z1)-ZV.z0)/zvSpan())*(A.y1-A.y0);
// depth at a canvas y, for zooming about the cursor
const dOfY=(A,y)=>ZV.z0+((y-A.y0)/(A.y1-A.y0))*zvSpan();
function band(g,A){
  const a=yOf(A,D.win[0]), b=yOf(A,D.win[1]);
  g.save(); g.beginPath(); g.rect(A.x0,A.y0,A.x1-A.x0,A.y1-A.y0); g.clip();
  // the tint competes with the density underneath in print; the two dashed
  // lines carry the window on their own
  if(!FIGLIKE()){ g.fillStyle='rgba(255,255,255,.07)'; g.fillRect(A.x0,a,A.x1-A.x0,b-a); }
  g.strokeStyle='rgba(255,255,255,.55)'; g.lineWidth=1; g.setLineDash([4,3]);
  g.beginPath(); g.moveTo(A.x0,a); g.lineTo(A.x1,a); g.moveTo(A.x0,b); g.lineTo(A.x1,b);
  g.stroke(); g.setLineDash([]); g.restore();
}
// Below the sensitivity depth the models are drawn, then dimmed: they are
// still what the solver returned, but they are not a statement about the
// ground, so they should not compete with the part that is.
function veilAt(g,A,z,label){
  if(z===null||z===undefined||z<ZV.z0||z>ZV.z1) return;
  const Y=yOf(A,z);
  g.save(); g.beginPath(); g.rect(A.x0,A.y0,A.x1-A.x0,A.y1-A.y0); g.clip();
  g.fillStyle='rgba(0,0,0,.52)'; g.fillRect(A.x0,Y,A.x1-A.x0,A.y1-Y);
  g.strokeStyle='rgba(255,255,255,.65)'; g.lineWidth=1.2; g.setLineDash([2,3]);
  g.beginPath(); g.moveTo(A.x0,Y); g.lineTo(A.x1,Y); g.stroke(); g.setLineDash([]);
  g.fillStyle='rgba(255,255,255,.8)'; g.font=FS(9)+'px ui-monospace,monospace';
  g.textAlign='left'; g.textBaseline='bottom';
  g.fillText(label+' '+z.toFixed(0)+' m', A.x0+4, Y-2);
  g.restore();
}
function note(g,A,txt){
  g.save(); g.fillStyle='rgba(255,255,255,.62)'; g.font=FS(9)+'px ui-monospace,monospace';
  g.textAlign='left'; g.textBaseline='bottom'; g.fillText(txt,A.x0+4,A.y1-4); g.restore();
}
function veil(g,A){
  if(!D.sens || D.sens.z<ZV.z0 || D.sens.z>ZV.z1) return;
  const Y=yOf(A,D.sens.z);
  g.save(); g.beginPath(); g.rect(A.x0,A.y0,A.x1-A.x0,A.y1-A.y0); g.clip();
  g.fillStyle='rgba(0,0,0,.52)'; g.fillRect(A.x0,Y,A.x1-A.x0,A.y1-Y);
  g.restore();
}
function sensline(g,A){
  if(!D.sens || D.sens.z<ZV.z0 || D.sens.z>ZV.z1) return;
  const Y=yOf(A,D.sens.z);
  g.save(); g.beginPath(); g.rect(A.x0,A.y0,A.x1-A.x0,A.y1-A.y0); g.clip();
  g.strokeStyle='rgba(255,255,255,.65)'; g.lineWidth=1.2; g.setLineDash([2,3]);
  g.beginPath(); g.moveTo(A.x0,Y); g.lineTo(A.x1,Y); g.stroke(); g.setLineDash([]);
  g.fillStyle='rgba(255,255,255,.8)'; g.font=FS(9)+'px ui-monospace,monospace';
  g.textAlign='left'; g.textBaseline='bottom';
  g.fillText('sensitivity depth '+D.sens.z.toFixed(0)+' m', A.x0+4, Y-2);
  g.restore();
}
// piecewise-constant: for a layered model, which is what it is
function steps(g,A,xof,v,top,bot,col,wd,dash,halo,alpha){
  g.save(); g.beginPath(); g.rect(A.x0,A.y0,A.x1-A.x0,A.y1-A.y0); g.clip();
  if(alpha!==undefined) g.globalAlpha=alpha;
  const path=()=>{g.beginPath(); let started=false;
    for(let i=0;i<v.length;i++){
      if(top[i]>ZV.z1) break;
      if(bot[i]<ZV.z0) continue;
      if(!isFinite(v[i])) continue;
      const X=xof(v[i]), ya=yOf(A,top[i]), yb=yOf(A,Math.min(bot[i],ZV.z1));
      if(!started){g.moveTo(X,ya);started=true;} else {g.lineTo(X,ya);}
      g.lineTo(X,yb);}};
  if(halo){g.strokeStyle=C_HALO; g.lineWidth=wd+2.2; g.setLineDash([]); path(); g.stroke();}
  g.strokeStyle=col; g.lineWidth=wd; g.setLineDash(dash||[]); path(); g.stroke();
  g.setLineDash([]); g.restore();
}
// smooth: a Catmull-Rom through the per-cell values at their cell centres.
// The percentiles are a summary of a distribution that varies continuously
// with depth, not a layered model, so they are drawn as a curve. The truth
// and the gate's models stay as steps, because those ARE layered models.
function smooth(g,A,xof,v,top,bot,col,wd,dash,halo){
  const pts=[];
  for(let i=0;i<v.length;i++){
    const zc=(top[i]+bot[i])/2;
    if(!isFinite(v[i])) continue;
    pts.push({x:xof(v[i]),y:yOf(A,zc)});
    if(zc>ZV.z1) break;
    if(zc<ZV.z0) continue;
  }
  if(pts.length<2) return;
  g.save(); g.beginPath(); g.rect(A.x0,A.y0,A.x1-A.x0,A.y1-A.y0); g.clip();
  g.lineJoin='round';
  // MONOTONE between points: the cardinal tangents are kept, but every control
  // point is clamped into the box spanned by the two points it lies between, so
  // the curve cannot overshoot either of them.
  const cl=(q,a,b)=>Math.max(Math.min(a,b),Math.min(Math.max(a,b),q));
  const trace=()=>{
    g.beginPath(); g.moveTo(pts[0].x,pts[0].y);
    for(let i=0;i<pts.length-1;i++){
      const p0=pts[i>0?i-1:0], p1=pts[i], p2=pts[i+1],
            p3=pts[i+2<pts.length?i+2:pts.length-1];
      g.bezierCurveTo(cl(p1.x+(p2.x-p0.x)/6,p1.x,p2.x), cl(p1.y+(p2.y-p0.y)/6,p1.y,p2.y),
                      cl(p2.x-(p3.x-p1.x)/6,p1.x,p2.x), cl(p2.y-(p3.y-p1.y)/6,p1.y,p2.y),
                      p2.x, p2.y);
    }
  };
  // a dark halo first, as steps() does, so a white line stays legible on the ramp
  if(halo){ g.strokeStyle=C_HALO; g.lineWidth=wd+2.2; g.setLineDash([]); trace(); g.stroke(); }
  g.strokeStyle=col; g.lineWidth=wd; g.setLineDash(dash||[]); trace(); g.stroke();
  g.setLineDash([]); g.restore();
}
// per-depth normalisation: each row is the marginal at that depth scaled to
// its own maximum, so a well-determined depth and a poorly determined one are
// both readable. A single global scale would wash out everything below the
// depth of investigation.
function hist(g,A,H,rmax,lo,hi,nb,top,bot){
  const bw=(hi-lo)/nb;
  // ONE SCALE PER PANEL, but a ROBUST one. The plain maximum is a single
  // spike -- the zero-water band at 45 m on test two holds far more counts
  // than any aquifer bin -- and normalising to it flattened the aquifer to
  // nearly nothing. The scale is the 97th percentile of the non-zero row
  // maxima, and anything above it clamps to full. Still one scale for the
  // whole panel; no depth is stretched to its own range.
  let GMAX=(()=>{
    const v=rmax.filter(x=>x>0).slice().sort((a,b)=>a-b);
    if(!v.length) return 1;
    return v[Math.min(v.length-1, Math.floor(0.97*v.length))];
  })();
  if(!(GMAX>0)) GMAX=1;
  g.save(); g.beginPath(); g.rect(A.x0,A.y0,A.x1-A.x0,A.y1-A.y0); g.clip();
  for(let i=0;i<H.length;i++){
    if(top[i]>ZV.z1) break;
    if(bot[i]<ZV.z0) continue;
    const ya=yOf(A,top[i]), yb=yOf(A,Math.min(bot[i],ZV.z1)), hgt=Math.max(1,yb-ya);
    // ONE SCALE PER PANEL. rmax[i] is the row maximum, so every depth was
    // stretched to full range and a depth where the ensemble is spread out
    // looked as dense as one where it is tight. The scale is now the largest
    // count anywhere in the panel, so pale means genuinely spread.
    const row=H[i], mx=GMAX;
    for(let j=0;j<nb;j++){
      const c=row[j]; if(!c) continue;
      const xa=A.x0+((j*bw))/(hi-lo)*(A.x1-A.x0);
      const xb=A.x0+(((j+1)*bw))/(hi-lo)*(A.x1-A.x0);
      // gamma 0.45: a little stronger than square root, so the mid densities
      // that carry the aquifer are visible rather than pale
      g.fillStyle=rampT(Math.pow(Math.min(1,c/mx),0.45));
      g.fillRect(xa,ya,Math.max(1,xb-xa)+0.4,hgt+0.4);
    }
  }
  g.restore();
}

const LOGT=[{v:-3,lab:'.001'},{v:-2,lab:'.01'},{v:-1,lab:'0.1'},{v:0,lab:'1'}];
const sxLog = A => (s => A.x0+((Math.log10(s)-D.aem.lo)/(D.aem.hi-D.aem.lo))*(A.x1-A.x0));

function drawAEM(TGT){
  const {g,w,h}=setup(TGT||document.getElementById('c1')); if(w<8) return;
  const xof=t=>PAD.l+((t.v-D.aem.lo)/(D.aem.hi-D.aem.lo))*(w-PAD.l-PAD.r);
  const A=frame(g,w,h,'conductivity S/m',LOGT,xof,'depth m');
  const X=sxLog(A);
  hist(g,A,D.aem.h,D.aem.rmax,D.aem.lo,D.aem.hi,D.aem.nb,aemTop,aemBot);
  band(g,A);
  smooth(g,A,X,D.aem.p05,aemTop,aemBot,PAL().ptl,1.8,[6,3]);
  smooth(g,A,X,D.aem.p95,aemTop,aemBot,PAL().ptl,1.8,[6,3]);
  smooth(g,A,X,D.aem.truth,aemTop,aemBot,PAL().tru,2.2,null,true);
  // p50 ON TOP of the truth: where the two coincide the question is whether the inversion found it, so the inversion's line is the one that must be visible.
  smooth(g,A,X,D.aem.p50,aemTop,aemBot,PAL().p50,2.4);
}
function drawSNMR(TGT){
  const {g,w,h}=setup(TGT||document.getElementById('c2')); if(w<8) return;
  const T=[{v:0,lab:'0'},{v:0.1,lab:'0.1'},{v:0.2,lab:'0.2'},{v:0.3,lab:'0.3'},{v:0.4,lab:'0.4'}];
  const xof=t=>PAD.l+((t.v-D.snmr.lo)/(D.snmr.hi-D.snmr.lo))*(w-PAD.l-PAD.r);
  const A=frame(g,w,h,'water content v/v',T,xof,'depth m');
  const X=s=>A.x0+((s-D.snmr.lo)/(D.snmr.hi-D.snmr.lo))*(A.x1-A.x0);
  const top=smrEdge.slice(0,-1), bot=smrEdge.slice(1);
  hist(g,A,D.snmr.h,D.snmr.rmax,D.snmr.lo,D.snmr.hi,D.snmr.nb,top,bot);
  band(g,A);
  // A THREE-POINT RUNNING MEAN on the displayed percentile lines only. The
  // spline already interpolates smoothly; the remaining wiggle is real
  // posterior structure on the 60-layer grid, so this is a presentation
  // choice and it is recorded in the figure's caption facts. The histogram
  // underneath is untouched and still shows the unfiltered spread.
  const f3=v=>v.map((_,i,a)=>{
    const lo_=Math.max(0,i-1), hi_=Math.min(a.length-1,i+1);
    let s=0,n=0; for(let k=lo_;k<=hi_;k++){ if(isFinite(a[k])){s+=a[k];n++;} }
    return n?s/n:a[i];
  });
  smooth(g,A,X,f3(D.snmr.p05),top,bot,PAL().ptl,1.8,[6,3]);
  smooth(g,A,X,f3(D.snmr.p95),top,bot,PAL().ptl,1.8,[6,3]);
  smooth(g,A,X,D.snmr.truth,top,bot,PAL().tru,2.2,null,true);
  // p50 ON TOP of the truth: where the two coincide the question is whether the inversion found it, so the inversion's line is the one that must be visible.
  smooth(g,A,X,f3(D.snmr.p50),top,bot,PAL().p50,2.4);
  if(!FIGLIKE() && (D.snmr.dlim===null||D.snmr.dlim===undefined)) note(g,A,'depth limit not stored');
  else veilAt(g,A,D.snmr.dlim,'depth limit');
}
function drawFit(TGT){
  const {g,w,h}=setup(TGT||document.getElementById('c2')); if(w<8) return;
  const F=D.fit;
  if(!F){ const A=frame(g,w,h,'',[],()=>-99,'');
    note(g,A,'SNMR data file not found'); return; }
  const qs=F.q, all=F.V.concat(F.sig).concat(F.haspred?F.p05.concat(F.p95):[]).filter(v=>v>0);
  const vlo=Math.log10(Math.min(...all))-0.08, vhi=Math.log10(Math.max(...all))+0.08;
  const qlo=Math.log10(Math.min(...qs))-0.05, qhi=Math.log10(Math.max(...qs))+0.05;
  const T=[]; for(let d=Math.ceil(qlo);d<=Math.floor(qhi);d++)
    T.push({v:d,lab:(d<0?'1e'+d:(d<4?String(Math.pow(10,d)):'1e'+d))});
  const xof=t=>PAD.l+((t.v-qlo)/(qhi-qlo))*(w-PAD.l-PAD.r);
  // Amplitude spans three decades while the noise is 0.07-2.5% of signal, so
  // a single log axis shows the sounding curve and hides the fit completely.
  // The panel is therefore split: the curve above, and below it the residuals
  // in units of the noise, which is where a 5-sigma misfit is actually visible.
  const x0=PAD.l,x1=w-PAD.r,y0=PAD.t,yB=h-PAD.b, SPLIT=0.60;
  const y1=y0+(yB-y0)*SPLIT-8, y2=y0+(yB-y0)*SPLIT+8;
  const X=q=>x0+((Math.log10(q)-qlo)/(qhi-qlo))*(x1-x0);
  const Y=v=>y1-((Math.log10(Math.max(v,1e-30))-vlo)/(vhi-vlo))*(y1-y0);
  g.fillStyle=GROUND; g.fillRect(x0,y0,x1-x0,y1-y0); g.fillRect(x0,y2,x1-x0,yB-y2);
  g.font=FS(9.5)+'px ui-monospace,monospace';
  g.strokeStyle=PAL().grid; g.lineWidth=1;
  for(const t of T){const px=xof(t); if(px<x0+1||px>x1-1)continue;
    g.beginPath();g.moveTo(px,y0);g.lineTo(px,y1);g.moveTo(px,y2);g.lineTo(px,yB);g.stroke();}
  for(let d=Math.ceil(vlo);d<=Math.floor(vhi);d++){
    const py=Y(Math.pow(10,d)); if(py<y0||py>y1)continue;
    g.beginPath();g.moveTo(x0,py);g.lineTo(x1,py);g.stroke();}
  g.fillStyle=css('--mute'); g.textAlign='center'; g.textBaseline='top';
  for(const t of T){const px=xof(t); if(px<x0-1||px>x1+1)continue; g.fillText(t.lab,px,yB+4);}
  g.textAlign='right'; g.textBaseline='middle';
  for(let d=Math.ceil(vlo);d<=Math.floor(vhi);d++){
    const py=Y(Math.pow(10,d)); if(py<y0||py>y1)continue;
    g.fillText(d<=0?'1e'+d:(d<4?String(Math.pow(10,d)):'1e'+d),x0-5,py);}
  g.save(); g.translate(11,(y0+y1)/2); g.rotate(-Math.PI/2);
  g.textAlign='center'; g.textBaseline='middle'; g.fillText('amplitude V',0,0); g.restore();

  // ---- upper: the sounding curve
  g.save(); g.beginPath(); g.rect(x0,y0,x1-x0,y1-y0); g.clip();
  if(F.haspred){
    g.strokeStyle=PAL().p50; g.lineWidth=1.8; g.beginPath();
    qs.forEach((q,i)=>{const px=X(q),py=Y(F.p50[i]); i?g.lineTo(px,py):g.moveTo(px,py);});
    g.stroke();
  }
  g.strokeStyle=C_BEST; g.lineWidth=1.4; g.setLineDash([5,3]); g.beginPath();
  qs.forEach((q,i)=>{const px=X(q),py=Y(F.sig[i]); i?g.lineTo(px,py):g.moveTo(px,py);});
  g.stroke(); g.setLineDash([]);
  g.fillStyle=PAL().tru;
  qs.forEach((q,i)=>{g.beginPath(); g.arc(X(q),Y(F.V[i]),2.6,0,6.284); g.fill();});
  g.restore();
  g.strokeStyle=css('--line'); g.lineWidth=1; g.strokeRect(x0,y0,x1-x0,y1-y0);
  g.fillStyle=css('--mute'); g.font=FS(9)+'px ui-monospace,monospace';
  g.textAlign='left'; g.textBaseline='top'; g.fillText('noise',x0+4,Y(F.sig[0])+3);

  // ---- lower: residuals in units of the noise
  const res = F.haspred ? qs.map((q,i)=>(F.V[i]-F.p50[i])/F.sig[i]) : qs.map(()=>0);
  const rhi = F.haspred
    ? Math.max(3, Math.ceil(Math.max(...res.map(Math.abs),
        ...qs.map((q,i)=>Math.abs((F.V[i]-F.p05[i])/F.sig[i])),
        ...qs.map((q,i)=>Math.abs((F.V[i]-F.p95[i])/F.sig[i])))))
    : 3;
  const R=r=>y2+(yB-y2)/2-(r/rhi)*((yB-y2)/2-3);
  g.save(); g.beginPath(); g.rect(x0,y2,x1-x0,yB-y2); g.clip();
  g.fillStyle='rgba(255,255,255,.13)'; g.fillRect(x0,R(1),x1-x0,R(-1)-R(1));
  if(F.haspred){
    g.fillStyle='rgba(0,229,255,.22)'; g.beginPath();
    qs.forEach((q,i)=>{const px=X(q),py=R((F.V[i]-F.p95[i])/F.sig[i]); i?g.lineTo(px,py):g.moveTo(px,py);});
    for(let i=qs.length-1;i>=0;i--) g.lineTo(X(qs[i]),R((F.V[i]-F.p05[i])/F.sig[i]));
    g.closePath(); g.fill();
  }
  g.strokeStyle='rgba(255,255,255,.55)'; g.lineWidth=1;
  g.beginPath(); g.moveTo(x0,R(0)); g.lineTo(x1,R(0)); g.stroke();
  if(F.haspred){
    g.strokeStyle=PAL().tru; g.lineWidth=1.2; g.fillStyle=PAL().tru;
    qs.forEach((q,i)=>{const px=X(q);
      g.beginPath(); g.moveTo(px,R(0)); g.lineTo(px,R(res[i])); g.stroke();
      g.beginPath(); g.arc(px,R(res[i]),2.4,0,6.284); g.fill();});
  }
  g.restore();
  g.strokeStyle=css('--line'); g.lineWidth=1; g.strokeRect(x0,y2,x1-x0,yB-y2);
  g.fillStyle=css('--mute'); g.font=FS(9.5)+'px ui-monospace,monospace';
  g.textAlign='right'; g.textBaseline='middle';
  g.fillText('+'+rhi,x0-5,R(rhi*0.92)); g.fillText('0',x0-5,R(0)); g.fillText('-'+rhi,x0-5,R(-rhi*0.92));
  g.save(); g.translate(11,(y2+yB)/2); g.rotate(-Math.PI/2);
  g.textAlign='center'; g.textBaseline='middle';
  g.fillText('residual / '+String.fromCharCode(963),0,0); g.restore();
  g.textAlign='right'; g.textBaseline='top';
  g.fillText('pulse moment q',x1,yB+15);
  // top of the upper panel: the bottom-left corner already carries 'noise'
  g.fillStyle='rgba(255,255,255,.72)'; g.font=FS(9.5)+'px ui-monospace,monospace';
  g.textAlign='right'; g.textBaseline='top';
  g.fillText(F.haspred
    ? ('median '+String.fromCharCode(967)+String.fromCharCode(178)+'/N = '
       +((F.chi2n_inv!==null && isFinite(F.chi2n_inv)) ? F.chi2n_inv.toFixed(2)
         : F.chi2n.toFixed(2))
       +((F.chi2n_inv!==null && isFinite(F.chi2n_inv))
         ? ' (own kernel; '+F.chi2n.toFixed(0)+' through the generating kernel)' : ''))
    : 'no kernel stored: measurements and noise only', x1-5, y0+4);
}
function drawGate(TGT){
  if(tab3==='fit'){ drawAemFit(TGT); return; }
  const {g,w,h}=setup(TGT||document.getElementById('c3')); if(w<8) return;
  const xof=t=>PAD.l+((t.v-D.aem.lo)/(D.aem.hi-D.aem.lo))*(w-PAD.l-PAD.r);
  const A=frame(g,w,h,'conductivity S/m',LOGT,xof,'depth m');
  const X=sxLog(A);
  band(g,A);
  // THE FAMILY IS WHAT CAN BE SHOWN. admIdx is the any-model admissible set,
  // but the model drawn for each member is the smoothest that fits, which
  // exists only where one does -- so drawing over admIdx put the lowest-misfit
  // model into the family wherever no smooth model fitted, silently mixing two
  // populations. Figures 3 and 4 say "the smooth models that fit", so the
  // family is exactly viewIdx().
  // THREE MODELS CARRY THE FIGURE: the lowest allowed conductance, the one
  // nearest the true window conductance, and the upper edge. Everything else
  // allowed is context, in a visible grey underneath.
  const V3=viewIdx();
  const tgtC=(D.truthC_fine!==null&&isFinite(D.truthC_fine))?D.truthC_fine:D.truthC;
  // NO TRUTH, NO "NEAREST TRUE". With tgtC null the distance is Infinity for
  // every model, so `near` stayed at V3[0] -- the SAME model as `lo` -- and
  // the panel drew it twice, dotted amber underneath and solid green on top,
  // while the key promised a nearest-true model that cannot exist at a field
  // site. The highlight is omitted instead.
  const HASTRUE = (tgtC!==null && tgtC!==undefined && isFinite(tgtC));
  // NO PERMANENT GREEN MODEL. Until 4 Dec 2026 the panel also drew the model
  // nearest the true window conductance, solid green, at all times -- the same
  // green as the selected model, so a reader scrolling through the nodes saw
  // two green lines and could not tell which one the slider was on. Ruled by
  // the user: green is for the selected model only. The lowest and highest
  // allowed conductances keep their amber and magenta highlights.
  const HL=(()=>{ if(!V3.length) return {};
    return {lo:V3[0], hi:V3[V3.length-1]}; })();
  // THREE COLOURS, NONE CYAN. Cyan is the ensemble median in panels a and b,
  // so reusing it in panel c made four different things one colour. These are
  // chosen to stay apart on white and on black, and each is named in the key
  // with its own swatch and its own dash.
  const HLC = HLCOL();
  const HLSTYLE={lo:{dash:[3,3],wd:2.2,col:HLC.lo},
                 near:{dash:null,wd:2.8,col:HLC.near},
                 hi:{dash:[9,4],wd:2.4,col:HLC.hi}};
  for(const k of V3){
    if(k===HL.lo||k===HL.hi) continue;   // drawn on top, later
    if(k===sel) continue;
    // a node that fell back is still drawn, in magenta, rather than passed off
    // as a smoothest model
    steps(g,A,X,modelOf(k).map(v=>Math.pow(10,v)),aemTop,aemBot,
          (useSmooth&&fellback(k))?C_FB_FAINT:PAL().fam,0.8);
  }
  const bi=D.gate.C.indexOf(D.gate.best);
  if(bi>=0 && bi!==sel)
    // the best fit is the default selection now, so the amber line would sit
    // under the green one; draw it only when the reader has moved off it
    steps(g,A,X,modelOf(bi).map(v=>Math.pow(10,v)),aemTop,aemBot,C_BEST,1.4,[5,3]);
  for(const key of ['lo','hi']){
    const k=HL[key]; if(k===undefined) continue;
    const st=HLSTYLE[key];
    steps(g,A,X,modelOf(k).map(v=>Math.pow(10,v)),aemTop,aemBot,st.col,st.wd,st.dash);
  }
  smooth(g,A,X,D.aem.truth,aemTop,aemBot,PAL().tru,2.4,null,true);
  const m=modelOf(sel).map(v=>Math.pow(10,v));
  if(!FIGLIKE()) steps(g,A,X,m,aemTop,aemBot,C_SEL,3.2,null,true);
  for(const i of (FIGLIKE()?[]:obOf(sel))){
    if(aemTop[i]>ZV.z1||aemBot[i]<ZV.z0) continue;
    const Y=(yOf(A,aemTop[i])+yOf(A,Math.min(aemBot[i],ZV.z1)))/2;
    g.beginPath(); g.arc(X(m[i]),Y,4.4,0,6.284);
    g.fillStyle='rgba(0,0,0,.8)'; g.fill();
    g.lineWidth=1.8; g.strokeStyle=PAL().lim; g.stroke();
  }
  // the sensitivity veil goes with the sensitivity line, which figure mode
  // does not draw; at a 100 m axis it would otherwise dim test one below
  // 84.6 m with no line to explain why
  if(!FIGLIKE()) veil(g,A);
  if(useSmooth && fellback(sel)){
    g.save(); g.fillStyle=C_FB; g.font=FS(9.5)+'px ui-monospace,monospace';
    g.textAlign='left'; g.textBaseline='top';
    g.fillText(String.fromCharCode(955)+String.fromCharCode(178)+' = '
               +(D.gate.mslam&&D.gate.mslam[sel]!==null?D.gate.mslam[sel]:'?')
               +'; a model as smooth as 10 does not fit', A.x0+4, A.y0+4); g.restore();
  }
  g.strokeStyle=css('--line'); g.lineWidth=1;
  g.strokeRect(A.x0,A.y0,A.x1-A.x0,A.y1-A.y0);
}
function drawChi(TGT){
  const {g,w,h}=setup(TGT||document.getElementById('c4')); if(w<8) return;
  const C=D.gate.C, lC=C.map(Math.log10);
  // the slider's bounds, not a second copy of them: the CSS insets the track
  // to x0 and x1, so any drift here would misalign the thumb silently
  const lo=AXLO, hi=AXHI;
  const y0=8,y1=h-26,x0=40,x1=w-8;
  const chis=D.gate.C.map((c,i)=>chiOf(i)).filter(isFinite);
  // The three rejected nodes reach chi2 49, 234 and 932. Scaling to them
  // flattens everything that matters; CLAMPING them to the top -- which this
  // did -- draws three different misfits as one horizontal line at a value
  // none of them has. Instead the axis covers the decision region, the curve
  // is clipped so it genuinely leaves the top, and each node above the axis
  // is marked with its own value.
  const cmin=Math.min(...chis)-1.5, cmax=D.tabs+8;
  const X=c=>x0+((Math.log10(c)-lo)/(hi-lo))*(x1-x0);
  const Y=v=>y1-((v-cmin)/(cmax-cmin))*(y1-y0);
  g.font=FS(9.5)+'px ui-monospace,monospace'; g.fillStyle=css('--mute');
  g.strokeStyle=css('--grid'); g.lineWidth=1;
  const TK=[0.01,0.02,0.05,0.1,0.2,0.5,1,2,5].filter(v=>Math.log10(v)>=lo&&Math.log10(v)<=hi);
  for(const v of TK){const x=X(v);
    g.beginPath();g.moveTo(x,y0);g.lineTo(x,y1);g.stroke();
    g.textAlign='center';g.textBaseline='top';
    g.fillText(v<1?String(v).replace(/^0/,''):String(v),x,y1+4);}
  // THE TWO REGIMES. Shade the conductances where no model as smooth as
  // lambda2 = 10 fits, so a reader can see at a glance which part of the
  // admissible range is bought with a rough model. Drawn under everything.
  if(D.gate.fb){
    g.save(); g.fillStyle=C_FB_FAINT; g.globalAlpha=0.30;
    for(let i=0;i<C.length;i++){
      if(!D.gate.fb[i]) continue;
      const lft = i===0 ? X(C[0]) : (X(C[i-1])+X(C[i]))/2;
      const rgt = i===C.length-1 ? X(C[C.length-1]) : (X(C[i])+X(C[i+1]))/2;
      g.fillRect(lft,y0,Math.max(1,rgt-lft),y1-y0);
    }
    g.restore();
    const any = D.gate.fb.some(v=>v);
    if(any){
      g.save(); g.fillStyle=C_FB; g.font=FS(9)+'px ui-monospace,monospace';
      g.textAlign='right'; g.textBaseline='top';
      g.fillText('shaded: needs a model rougher than '
                 +String.fromCharCode(955)+String.fromCharCode(178)+' = 10', x1-2, y0+2);
      g.restore();
    }
  }
  g.strokeStyle=css('--hot'); g.setLineDash([5,3]); g.beginPath();
  g.moveTo(x0,Y(D.tabs)); g.lineTo(x1,Y(D.tabs)); g.stroke();
  g.strokeStyle=css('--acc2'); g.beginPath();
  g.moveTo(x0,Y(D.trel)); g.lineTo(x1,Y(D.trel)); g.stroke(); g.setLineDash([]);
  g.textAlign='left'; g.textBaseline='bottom'; g.fillStyle=css('--hot');
  g.fillText('N + 3.84 = '+F(D.tabs,2), x0+3, Y(D.tabs)-1);
  g.fillStyle=css('--acc2');
  g.fillText('best fit + 3.84 = '+F(D.trel,2), x0+3, Y(D.trel)-1);
  g.strokeStyle=css('--grid'); g.textAlign='right'; g.textBaseline='middle';
  g.fillStyle=css('--mute');
  for(const v of [30,40,50]){ if(v<cmin||v>cmax) continue;
    g.beginPath(); g.moveTo(x0,Y(v)); g.lineTo(x1,Y(v)); g.stroke();
    g.fillText(String(v),x0-4,Y(v)); }
  g.strokeStyle=css('--line'); g.beginPath();
  g.moveTo(x0,y0); g.lineTo(x0,y1); g.lineTo(x1,y1); g.stroke();
  g.fillStyle=css('--mute'); g.textAlign='right'; g.textBaseline='top';
  g.fillText('window conductance S',x1,y1+14);
  g.save(); g.translate(11,(y0+y1)/2); g.rotate(-Math.PI/2);
  g.textAlign='center'; g.textBaseline='middle'; g.fillText('min '+String.fromCharCode(967)+String.fromCharCode(178),0,0); g.restore();
  g.save(); g.beginPath(); g.rect(x0,y0-2,x1-x0,y1-y0+2); g.clip();
  // THE EVIDENCE, NOT JUST THE VERDICT. Ruled by the user 6 Dec 2026: plot
  // misfit against conductance and the models and let the reader decide.
  // Under the minimum curve, each lambda2 rung's own curve, faint, so the
  // minimum can be seen being taken; the edge finder's probes, which are the
  // only record of what happened BETWEEN nodes; and the artefact's two edges.
  if(D.gate.rungs && D.gate.rungC){
    const ks=Object.keys(D.gate.rungs).sort((a,b)=>+a-+b);
    g.save(); g.globalAlpha=0.35; g.lineWidth=1; g.setLineDash([2,3]);
    ks.forEach((k,j)=>{ const v=D.gate.rungs[k]; g.strokeStyle=css('--mute'); g.beginPath(); let on=false;
      D.gate.rungC.forEach((c,i)=>{ const y=v[i]; if(y===null||!isFinite(y)){on=false;return;}
        const px=X(c),py=Y(Math.min(y,cmax+6)); on?g.lineTo(px,py):g.moveTo(px,py); on=true; });
      g.stroke(); });
    g.restore();
  }
  if(D.gate.probes){
    g.save(); g.lineWidth=1.1;
    D.gate.probes.forEach(p=>{ const px=X(p.C); if(px<x0||px>x1) return;
      if(p.capped){ g.strokeStyle=css('--hot'); g.globalAlpha=.7;      // ran out of steps: an upper bound, drawn as a tick at the top
        g.beginPath(); g.moveTo(px,y0+2); g.lineTo(px,y0+9); g.stroke();
      } else { const py=Y(Math.min(p.chi2,cmax+6)); g.strokeStyle=css('--acc2'); g.globalAlpha=.9;   // settled probe: a small x
        g.beginPath(); g.moveTo(px-3,py-3); g.lineTo(px+3,py+3); g.moveTo(px-3,py+3); g.lineTo(px+3,py-3); g.stroke(); } });
    g.restore();
  }
  if(D.gate.edges){
    g.save(); g.lineWidth=1.4; g.font=FS(9)+'px ui-monospace,monospace'; g.textBaseline='bottom';
    [['lo',D.gate.edges.lo,D.gate.edges.lokind],['hi',D.gate.edges.hi,D.gate.edges.hikind]].forEach(([w,c,k])=>{
      if(c===null||!isFinite(c)) return; const px=X(c); if(px<x0||px>x1) return;
      g.strokeStyle = k==='data' ? css('--acc') : css('--hot'); g.setLineDash(k==='data'?[]:[3,3]);
      g.beginPath(); g.moveTo(px,y1); g.lineTo(px,y1-14); g.stroke(); g.setLineDash([]);
      g.fillStyle=g.strokeStyle; g.textAlign = w==='lo' ? 'left' : 'right';
      g.fillText('edge: '+(k||'?'), px+(w==='lo'?3:-3), y1-15); });
    g.restore();
  }
  g.strokeStyle=css('--acc'); g.lineWidth=1.8; g.beginPath();
  C.forEach((c,i)=>{const px=X(c),py=Y(chiOf(i)); i?g.lineTo(px,py):g.moveTo(px,py);});
  g.stroke();
  C.forEach((c,i)=>{ if(chiOf(i)>cmax) return;
    const px=X(c), py=Y(chiOf(i));
    if(useSmooth && fellback(i)){            // marked, not silently substituted
      g.beginPath(); g.moveTo(px,py-4); g.lineTo(px+4,py); g.lineTo(px,py+4); g.lineTo(px-4,py);
      g.closePath(); g.fillStyle=C_FB; g.fill();
      g.lineWidth=1; g.strokeStyle=css('--panel'); g.stroke();
    } else if(D.gate.capped && D.gate.capped[i]){   // hit the step cap: chi2 is an upper bound, so hollow
      g.beginPath();g.arc(px,py,3.2,0,6.284);
      g.lineWidth=1.4; g.strokeStyle=D.gate.adm[i]?css('--acc'):css('--mute'); g.stroke();
    } else {
      g.beginPath();g.arc(px,py,2.6,0,6.284);
      g.fillStyle=D.gate.adm[i]?css('--acc'):css('--mute');g.fill();
    }});
  // one line of key, so hollow/x/tick are not a puzzle
  if(D.gate.probes||D.gate.capped){
    g.save(); g.font=FS(8.5)+'px ui-monospace,monospace'; g.fillStyle=css('--mute');
    g.textAlign='right'; g.textBaseline='bottom';
    g.fillText('filled: settled   hollow: hit the step cap (upper bound)   x: edge probe   tick: capped probe', x1-2, y1-2);
    g.restore();
  }
  g.restore();
  // nodes off the top, each with its own value
  g.fillStyle=css('--mute'); g.font=FS(9)+'px ui-monospace,monospace';
  g.textAlign='center'; g.textBaseline='top';
  C.forEach((c,i)=>{ if(chiOf(i)<=cmax) return;
    const px=X(c);
    g.beginPath(); g.moveTo(px,y0+1); g.lineTo(px-3.4,y0+6); g.lineTo(px+3.4,y0+6);
    g.closePath(); g.fill();
    g.fillText(String(Math.round(chiOf(i))),px,y0+7);});
  g.strokeStyle=css('--hot'); g.lineWidth=1.3; g.setLineDash([2,2]); g.beginPath();
  g.moveTo(X(D.truthC),y0); g.lineTo(X(D.truthC),y1); g.stroke(); g.setLineDash([]);
  // the slider's position, as a marker that moves along the curve
  const sc=D.gate.C[sel], sy=Y(chiOf(sel)), sx=X(sc);
  g.strokeStyle=css('--ink'); g.globalAlpha=.45; g.lineWidth=1.2;
  g.beginPath(); g.moveTo(sx,y0); g.lineTo(sx,y1); g.stroke();
  g.beginPath(); g.moveTo(x0,sy); g.lineTo(sx,sy); g.stroke(); g.globalAlpha=1;
  g.beginPath(); g.arc(sx,sy,7.5,0,6.284);
  g.fillStyle=C_SEL; g.fill();
  g.lineWidth=2.4; g.strokeStyle=css('--panel'); g.stroke();
  g.lineWidth=1.2; g.strokeStyle=css('--ink'); g.beginPath(); g.arc(sx,sy,8.8,0,6.284); g.stroke();
  g.font=FS(10)+'px ui-monospace,monospace'; g.fillStyle=css('--ink');
  g.textAlign = sx>(x0+x1)/2 ? 'right' : 'left';
  g.textBaseline='bottom';
  g.fillText(String.fromCharCode(967)+String.fromCharCode(178)+' '+F(chiOf(sel),2),
             sx+(sx>(x0+x1)/2?-13:13), sy+4);
}

// ---- conductance over a depth range, for one model (S/m per cell)
function cond(m,a,b){let s=0;
  for(let i=0;i<m.length;i++){
    const ov=Math.max(0,Math.min(aemBot[i],b)-Math.max(aemTop[i],a));
    if(ov>0) s+=m[i]*ov;}
  return s;}

const admIdx = D.gate.C.map((c,i)=>i).filter(i=>D.gate.adm[i]);
// THE SLIDER SPANS WHAT CAN BE SEEN, not what the any-model rule admits.
// Those differ: a conductance can be admissible because some rung fits while
// the model actually displayed -- the smoothest that fits -- exists only
// where one does. Stepping onto such a position showed nothing new and read
// as a dead step. One list per toggle, so flipping the toggle re-spans it.
const viewSm  = D.gate.C.map((c,i)=>i).filter(i=>!!(D.gate.ms && D.gate.ms[i]));
const viewLow = D.gate.C.map((c,i)=>i).filter(i=>!!D.gate.m[i]);
const viewIdx = () => (useSmooth && viewSm.length) ? viewSm : viewLow;
// THE SLIDER IS A POSITION ON THE MISFIT PANEL'S LOG AXIS, not an index.
// The nodes are not evenly spaced in log conductance -- 0.016 to 5.06 S in
// twelve steps, bunched at the ends -- so an index slider put the thumb at
// an even fraction while the node it selected sat somewhere else entirely on
// the axis above. These bounds are drawChi()'s, to the digit.
const AXLO = Math.min(...D.gate.C.map(Math.log10)) - 0.08;
const AXHI = Math.max(...D.gate.C.map(Math.log10)) + 0.08;
const SDIV = 1000;                              // slider resolution
const posOf = i => Math.round(((Math.log10(D.gate.C[i]) - AXLO) / (AXHI - AXLO)) * SDIV);
function nearestViewable(pos){
  const lv = AXLO + (pos / SDIV) * (AXHI - AXLO);
  const V = viewIdx(); let best = V[0], bd = Infinity;
  for(const i of V){ const d = Math.abs(Math.log10(D.gate.C[i]) - lv);
                     if(d < bd){ bd = d; best = i; } }
  return best;
}
// DEFAULT: the smoothest model that fits. Ruled 25 Nov 2026 -- the
// lowest-misfit model is the roughest rung and overfits the noise, so it is
// now the alternative, not the default.
let useSmooth=true;
// A node whose smoothest search fell back carries the min-chi2 model and is
// MARKED, not quietly substituted: the fan would otherwise mix two kinds of
// model with nothing to say which is which.
const fellback = k => !!(D.gate.fb && D.gate.fb[k]);
// fellback no longer means "no smoother model exists", it means "the
// smoothest that fits is below lambda2 = 1". The model IS the smoothest that
// fits and should still be drawn; the mark says how rough it had to be.
const hasSm    = k => !!(D.gate.ms && D.gate.ms[k]);
const modelOf  = k => (useSmooth && hasSm(k)) ? D.gate.ms[k] : D.gate.m[k];
const chiOf    = k => (useSmooth && hasSm(k) && D.gate.mschi2 && D.gate.mschi2[k]!==null)
  ? D.gate.mschi2[k] : D.gate.chi2[k];
// the stored `ob` lists belong to the min-chi2 models; for the smoothest ones
// recompute with the same predicate the gate uses
const obOf = k => (useSmooth && hasSm(k))
  ? D.gate.ms[k].map((v,i)=>[v,i]).filter(([v])=>v<=D.mb[0]+1e-9||v>=D.mb[1]-1e-9).map(([,i])=>i)
  : D.gate.ob[k];
// OPEN ON THE LOWEST-MISFIT ADMISSIBLE NODE. Chosen 19 Nov after the previous
// default -- the node nearest the geometric centre of the admissible range --
// put the confined column on 0.5060 S, a node with 15 of 65 cells resting on a
// stated limit, sitting between two clean ones. That rule picks on the range's
// arithmetic alone and never looks at the model it is about to show; on a band
// spanning a factor of 126 it lands wherever the ends happen to be. It looked
// right on the unconfined column only by luck.
//
// The lowest-misfit node is defined by the DATA, not by the range: 1.6000 S on
// the confined column and 0.2014 S on the unconfined one, and neither has a
// cell on a limit. It is a representative of the admissible set, not the
// answer -- the slider moves through every other node.
let sel = admIdx.reduce((a,b)=> D.gate.chi2[b] < D.gate.chi2[a] ? b : a, admIdx[0]);

// Conductance above and below the window, as a factor of the lowest-misfit
// model: the compensation the forced conductance is paid for with. Exported
// per node rather than shown, so the table stays still.
const ZB=Math.min(D.zmax,80.7);
function ratios(k){
  const bi=D.gate.C.indexOf(D.gate.best);
  const mk=modelOf(k).map(v=>Math.pow(10,v)), bm=modelOf(bi).map(v=>Math.pow(10,v));
  return [cond(mk,0,D.win[0])/cond(bm,0,D.win[0]),
          cond(mk,D.win[1],ZB)/cond(bm,D.win[1],ZB)];
}
function say(){
  // sigma_bulk moves with the selected conductance, so the clay caps must be
  // recomputed whenever anything redraws -- otherwise choosing a lower
  // conductance leaves the fraction above what that conductance can carry.
  if(typeof couple === 'function' && document.getElementById('sCS')) couple('refresh');
  const C=D.gate.C[sel], chi=chiOf(sel);
  const mm=modelOf(sel).map(v=>Math.pow(10,v));
  const th=+document.getElementById('sP').value, ex=+document.getElementById('sM').value;
  // THE THREE ARE ONE QUANTITY. clay term = fraction x sigma_clay, and
  // carries = clay term / sigma_bulk. Whichever the reader last moved is
  // held; the dependent one follows. sigma_bulk comes from the selected
  // gate conductance, so the coupling changes as the slider moves too.
  const kf=+document.getElementById('sK').value/100;
  const sigb=C/D.thick, clay=kf*sigb;
  // sigma_w = (sigma_bulk - clay) / theta^m, the relation Stage 5 uses. Clay
  // can only ADD conductance, so clay = 0 gives the MOST saline reading the
  // data allow; every step of this slider lowers it.
  const tds=(sigb-clay)/Math.pow(th,ex)*D.pet.mgl;
  const ceilK=D.pet.scmax*D.pet.c0*Math.max(0,1-th/D.pet.phiref);
  const overK=clay>Math.min(ceilK,D.pet.cp[1]);
  const ob=obOf(sel);
  const row=(k,v,t)=>'<tr><td class="k">'+k+'</td><td class="v">'+v+
    '</td><td class="t">'+(t===undefined?'&middot;':t)+'</td></tr>';
  document.getElementById('say').innerHTML =
    '<colgroup><col class="k"><col class="v"><col class="t"></colgroup>'+
    '<thead><tr><th class="k"></th><th>selected</th><th>true</th></tr></thead><tbody>'+
    row('window conductance', F(C,4)+' S', F(D.truthC,4)+' S')+
    // THE RUNG IS PART OF THE MISFIT. A chi2 means nothing without saying how
    // smooth the model that achieved it was, and a value that fits only below
    // lambda2 = 10 is bought with a rougher model than the headline edge
    // allows. Marked here as well as shaded on the curve.
    row('misfit', String.fromCharCode(967)+String.fromCharCode(178)+' '+F(chi,2)+
        (useSmooth && D.gate.mslam && D.gate.mslam[sel]!==null
          ? ' <em>at '+String.fromCharCode(955)+String.fromCharCode(178)+' = '
            +D.gate.mslam[sel]+(fellback(sel)?', rougher than 10':'')+'</em>'
          : ''))+
    row('on a limit', ob.length===0 ? '0 <em>of '+mm.length+'</em>'
        : ob.length+' <em>of '+mm.length+', from '+F(aemTop[ob[0]],1)+' m</em>')+
    row('clay term', F(clay,4)+' S/m <em>'+Math.round(kf*100)+'%'+
        (overK?', past the ceiling':'')+'</em>',
        F(D.claytrue.term,4)+' S/m  '+Math.round(D.claytrue.frac*100)+'%')+
    row('pore water', Math.round(tds).toLocaleString()+' mg/L'+
        (kf===0?' <em>most saline allowed</em>':''),
        Math.round(D.claytrue.tds).toLocaleString()+' mg/L')+
    '</tbody>';
  document.getElementById('oC').textContent=F(C,4)+' S';
  document.getElementById('oP').textContent=F(th,3);
  document.getElementById('oM').textContent=F(ex,2);
  document.getElementById('oK').textContent=Math.round(kf*100)+'% / '+F(clay,4);
  {
    const sc=Math.pow(10,+document.getElementById('sCS').value);
    const cf=+document.getElementById('sCF').value/100;
    const cap=0.95*sigbNow();
    document.getElementById('oCS').textContent=F(sc,3)+' S/m '+clayName(sc)+
      (sc*cf >= cap*0.999 ? ' at the limit' : '');
    document.getElementById('oCF').textContent=F(cf*100,1)+'%'+
      (sc > 0 ? '  max '+F(100*Math.min(0.50,cap/sc),1)+'%' : '');
  }
}

function csv(){
  const L=['block,key1,key2,value'];
  const bw1=(D.aem.hi-D.aem.lo)/D.aem.nb;
  for(let i=0;i<D.aem.h.length;i++)for(let j=0;j<D.aem.nb;j++){const c=D.aem.h[i][j];
    if(c) L.push('aem_hist,'+F(D.aem.z[i],3)+','+F(D.aem.lo+(j+0.5)*bw1,4)+','+c);}
  for(let i=0;i<D.aem.z.length;i++) L.push('aem_lines,'+F(D.aem.z[i],3)+',p05_p50_p95_truth,'+
    F(D.aem.p05[i],6)+' '+F(D.aem.p50[i],6)+' '+F(D.aem.p95[i],6)+' '+F(D.aem.truth[i],6));
  const bw2=(D.snmr.hi-D.snmr.lo)/D.snmr.nb;
  for(let i=0;i<D.snmr.h.length;i++)for(let j=0;j<D.snmr.nb;j++){const c=D.snmr.h[i][j];
    if(c) L.push('snmr_hist,'+F(D.snmr.z[i],3)+','+F(D.snmr.lo+(j+0.5)*bw2,4)+','+c);}
  for(let i=0;i<D.snmr.z.length;i++) L.push('snmr_lines,'+F(D.snmr.z[i],3)+',p05_p50_p95_truth,'+
    F(D.snmr.p05[i],6)+' '+F(D.snmr.p50[i],6)+' '+F(D.snmr.p95[i],6)+' '+F(D.snmr.truth[i],6));
  for(let k=0;k<D.gate.C.length;k++){
    L.push('gate_node,'+F(D.gate.C[k],6)+',chi2_admissible,'+F(D.gate.chi2[k],6)+' '+D.gate.adm[k]);
    if(D.gate.adm[k]){ const r=ratios(k);
      L.push('gate_ratio,'+F(D.gate.C[k],6)+',above_0_'+F(D.win[0],1)+'_below_'+
             F(D.win[1],1)+'_'+F(ZB,1)+',' +F(r[0],6)+' '+F(r[1],6)); }
    const ob=new Set(D.gate.ob[k]);
    for(let i=0;i<D.gate.m[k].length;i++)
      L.push('gate_model,'+F(D.gate.C[k],6)+','+F(D.aem.z[i],3)+','+
        F(Math.pow(10,D.gate.m[k][i]),6)+' '+(ob.has(i)?1:0));}
  return L.join('\n');
}

let tab2='wc';
let tab3='cond';
function draw2(TGT){ tab2==='wc' ? drawSNMR(TGT) : drawFit(TGT); }
function redraw(){drawAEM();draw2();drawGate();drawChi();say();}
function refresh(){drawGate();drawChi();say();}

// ---------------------------------------------------------------- AEM fit
// THE AEM DATA FIT. Observed decay per moment with noise bars, the selected
// model's response over it on log-log axes, and residuals in units of sigma
// below with the +-1 band. Gates beyond 2 sigma are ringed, because a fit
// that is good on average can still be systematically wrong at late time,
// which is where the conductance the gate forces actually shows.
// THE THREE CONDUCTANCES OF THE FIGURE, chosen from the page's own data so
// they cannot drift from the gate: the node nearest the true window
// conductance, the highest node that fits with a model as smooth as
// lambda2 = 10 (the smooth-model edge), and the first node above it, which
// the smooth rule rejects.
function figTriple(){
  const V=viewIdx(); if(!V.length) return [];
  const tgt=(D.truthC_fine!==null&&isFinite(D.truthC_fine))?D.truthC_fine:D.truthC;
  let iT=V[0], bd=Infinity;
  for(const i of V){ const d=Math.abs(Math.log10(D.gate.C[i]/tgt)); if(d<bd){bd=d;iT=i;} }
  const sm=V.filter(i=>!fellback(i));
  const iE=sm.length?sm[sm.length-1]:iT;
  const above=D.gate.C.map((c,i)=>i).filter(i=>i>iE);
  const iR=above.length?above[0]:null;
  const out=[{i:iT,lab:'true conductance',col:PAL().tru},
             {i:iE,lab:'smooth-model edge',col:C_SEL}];
  if(iR!==null) out.push({i:iR,lab:'first rejected above',col:C_FB});
  return out;
}

function drawAemFit(TGT){
  const {g,w,h}=setup(TGT||document.getElementById('c3')); if(w<8) return;
  // AF, not F: the page already has F(x,n) as its number formatter, and a
  // local const F shadowed it, so the legend's F(sv.C,3) threw
  // "F is not a function" -- which silently cost the legend AND the whole
  // residual panel, because both come after it.
  const AF=D.aemfit; if(!AF){return;}
  const FIG3 = (FIGMODE==='aemfit') || FIG3OVERRIDE;
  const pred = (useSmooth ? AF.pred : AF.predlow)[sel];
  const res  = (useSmooth ? AF.res  : AF.reslow)[sel];
  const chi2 = (useSmooth ? AF.chi2 : AF.chi2low)[sel];
  const nlow = AF.nlow, n = AF.obs.length;
  const t = AF.tlow.concat(AF.thigh);
  // split height: decays on top, residuals below
  const padL=46, padR=8, padT=16, gapV=10;
  const hTop=Math.round((h-padT-24)*0.62), hBot=h-padT-24-hTop-gapV;
  const x0=padL, x1=w-padR, yT0=padT, yT1=padT+hTop, yB0=yT1+gapV, yB1=yB0+hBot;
  // log-log axes over both moments, drawn as two series on one time axis
  const tmin=Math.min(...t), tmax=Math.max(...t);
  const amin=Math.max(1e-18, Math.min(...AF.obs.map(Math.abs))*0.5);
  const amax=Math.max(...AF.obs.map(Math.abs))*2;
  const X=v=>x0+((Math.log10(v)-Math.log10(tmin))/(Math.log10(tmax)-Math.log10(tmin)))*(x1-x0);
  const Y=v=>yT1-((Math.log10(Math.max(Math.abs(v),amin))-Math.log10(amin))/
                  (Math.log10(amax)-Math.log10(amin)))*(yT1-yT0);
  // THE PLOT GROUND. Every other panel fills its interior with GROUND through
  // frame() and draws light content on it; this one did not, so it drew white
  // lines -- PAL().tru is #ffffff -- straight onto the page background. On the
  // default LIGHT theme that is white on #f1f4f4, which is why the tab looked
  // empty. Both halves now get the ground and a box, as frame() gives the
  // depth panels.
  g.fillStyle=GROUNDC(); g.fillRect(x0,yT0,x1-x0,yT1-yT0); g.fillRect(x0,yB0,x1-x0,yB1-yB0);
  g.strokeStyle=PAL().grid; g.lineWidth=1;
  g.font=FS(9)+'px ui-monospace,Menlo,Consolas,monospace';
  for(let e=Math.ceil(Math.log10(tmin)); e<=Math.floor(Math.log10(tmax)); e++){
    const x=X(Math.pow(10,e));
    g.beginPath(); g.moveTo(x,yT0); g.lineTo(x,yT1); g.stroke();
    g.beginPath(); g.moveTo(x,yB0); g.lineTo(x,yB1); g.stroke();
    g.fillStyle=css('--mute');
    g.textAlign='center'; g.textBaseline='top';
    g.fillText('1e'+e, x, yB1+4);
  }
  // decades on the amplitude axis, so the reader can see how many there are
  for(let e=Math.ceil(Math.log10(amin)); e<=Math.floor(Math.log10(amax)); e++){
    const y=Y(Math.pow(10,e)); if(y<yT0||y>yT1) continue;
    g.strokeStyle=PAL().grid; g.beginPath(); g.moveTo(x0,y); g.lineTo(x1,y); g.stroke();
    g.fillStyle=css('--mute'); g.textAlign='right'; g.textBaseline='middle';
    g.fillText('1e'+e, x0-5, y);
  }
  g.strokeStyle=css('--line'); g.lineWidth=1;
  g.strokeRect(x0,yT0,x1-x0,yT1-yT0); g.strokeRect(x0,yB0,x1-x0,yB1-yB0);
  g.fillStyle=css('--mute'); g.textAlign='left'; g.textBaseline='bottom';
  g.save(); g.translate(11,(yT0+yT1)/2); g.rotate(-Math.PI/2);
  g.textAlign='center'; g.textBaseline='middle';
  g.fillText('dB/dt  V/Am^2',0,0); g.restore();
  g.save(); g.translate(11,(yB0+yB1)/2); g.rotate(-Math.PI/2);
  g.textAlign='center'; g.textBaseline='middle';
  g.fillText('residual  '+String.fromCharCode(963),0,0); g.restore();
  g.fillStyle=css('--mute'); g.textAlign='right'; g.textBaseline='top';
  g.fillText('time s', x1, yB1+15);
  // the true model, faint, behind everything
  if(AF.truth){
    g.save(); g.globalAlpha=0.55; g.strokeStyle=PAL().tru; g.lineWidth=1.4;
    [[0,nlow],[nlow,n]].forEach(([a,b])=>{
      g.beginPath();
      for(let i=a;i<b;i++){ const x=X(t[i]), y=Y(AF.truth.pred[i]);
        i===a?g.moveTo(x,y):g.lineTo(x,y); }
      g.stroke();
    });
    g.restore();
  }
  // observed, with noise bars. INSIDE the ground, so the content is light --
  // css('--fg') is dark on the light theme and would disappear here, which is
  // the same mistake in miniature.
  g.strokeStyle=PAL().lim; g.lineWidth=1;
  for(let i=0;i<n;i++){
    const x=X(t[i]);
    g.beginPath(); g.moveTo(x,Y(AF.obs[i]-AF.sig[i])); g.lineTo(x,Y(AF.obs[i]+AF.sig[i])); g.stroke();
    g.beginPath(); g.arc(x,Y(AF.obs[i]),1.8,0,6.284); g.fillStyle=PAL().lim; g.fill();
  }
  // the model response(s)
  const series = FIG3
    ? figTriple().map(o=>({pred:(D.gate.ms&&D.gate.ms[o.i]?AF.pred:AF.predlow)[o.i],
                           res:(D.gate.ms&&D.gate.ms[o.i]?AF.res:AF.reslow)[o.i],
                           chi2:(D.gate.ms&&D.gate.ms[o.i]?AF.chi2:AF.chi2low)[o.i],
                           C:D.gate.C[o.i], lab:o.lab, col:o.col}))
    : [{pred:pred,res:res,chi2:chi2,C:D.gate.C[sel],
        lab:(useSmooth?'smoothest that fits':'lowest misfit'),
        col:(useSmooth?C_SEL:C_BEST)}];
  for(const sv of series){
    g.strokeStyle=sv.col; g.lineWidth=FIG3?1.6:1.8;
    [[0,nlow],[nlow,n]].forEach(([a,b])=>{
      g.beginPath();
      for(let i=a;i<b;i++){ const x=X(sv.pred[i]!==undefined?t[i]:t[i]), y=Y(sv.pred[i]);
        i===a?g.moveTo(x,y):g.lineTo(x,y); }
      g.stroke();
    });
  }
  if(FIG3){
    g.font=FS(10)+'px ui-monospace,Menlo,Consolas,monospace';
    g.textAlign='left'; g.textBaseline='top';
    // a backing box: the decays run through the top-left corner, and three
    // coloured lines of text over a curve are not readable at print size
    const lines=series.map(sv=>'\u2014 '+sv.lab+'  '+F(sv.C,3)+' S  '+
        String.fromCharCode(967)+String.fromCharCode(178)+' '+sv.chi2.toFixed(1));
    const lw=Math.max(...lines.map(L=>g.measureText(L).width));
    g.save(); g.fillStyle='rgba(0,0,0,.55)';
    g.fillRect(x0+3, yT0+2, lw+10, series.length*13+5); g.restore();
    let yy=yT0+5;
    for(const sv of series){
      g.fillStyle=sv.col;
      g.fillText(lines[series.indexOf(sv)], x0+8, yy);
      yy+=13;
    }
  }
  // ---- residuals in sigma
  const rmax = FIG3
    ? Math.max(3, Math.ceil(Math.max(...figTriple().map(o=>
        Math.max(...((D.gate.ms&&D.gate.ms[o.i]?AF.res:AF.reslow)[o.i]).map(Math.abs))))))
    : Math.max(3, Math.ceil(Math.max(...res.map(Math.abs))));
  const YR=v=>yB0+((rmax-v)/(2*rmax))*(yB1-yB0);
  g.save(); g.fillStyle=C_FB_FAINT; g.globalAlpha=0.35;
  g.fillRect(x0,YR(1),x1-x0,YR(-1)-YR(1)); g.restore();
  g.strokeStyle=PAL().faint; g.lineWidth=1; g.beginPath();
  g.moveTo(x0,YR(0)); g.lineTo(x1,YR(0)); g.stroke();
  if(FIG3){
    for(const sv of series){
      g.strokeStyle=sv.col; g.lineWidth=1.4; g.beginPath();
      for(let i=0;i<n;i++){ const x=X(t[i]), y=YR(Math.max(-rmax,Math.min(rmax,sv.res[i])));
        i===0?g.moveTo(x,y):g.lineTo(x,y); }
      g.stroke();
    }
  } else {
    for(let i=0;i<n;i++){
      const x=X(t[i]), y=YR(Math.max(-rmax,Math.min(rmax,res[i])));
      g.beginPath(); g.moveTo(x,YR(0)); g.lineTo(x,y); g.strokeStyle=PAL().faint; g.stroke();
      g.beginPath(); g.arc(x,y,2.1,0,6.284);
      g.fillStyle = Math.abs(res[i])>2 ? C_FB : PAL().lim; g.fill();
      if(Math.abs(res[i])>2){ g.lineWidth=1.2; g.strokeStyle=C_FB;
        g.beginPath(); g.arc(x,y,4.2,0,6.284); g.stroke(); }
    }
  }
  g.fillStyle=css('--mute'); g.textAlign='right'; g.textBaseline='middle';
  g.font=FS(9)+'px ui-monospace,Menlo,Consolas,monospace';
  g.fillText('+'+rmax, x0-5, YR(rmax));
  g.fillText('0', x0-5, YR(0));
  g.fillText('-'+rmax, x0-5, YR(-rmax));
  // the numbers
  if(FIG3) return;
  const over = res.filter(v=>Math.abs(v)>2).length;
  g.fillStyle=PAL().lim; g.font=FS(10)+'px ui-monospace,Menlo,Consolas,monospace';
  g.textAlign='left'; g.textBaseline='top';
  g.fillText(String.fromCharCode(967)+String.fromCharCode(178)+' = '+chi2.toFixed(2)
             +' / N = '+n+'   threshold '+D.tabs.toFixed(2)
             +(over? '   '+over+' gate'+(over>1?'s':'')+' beyond 2'+String.fromCharCode(963) : '')
             +(AF.truth? '   true model '+String.fromCharCode(967)+String.fromCharCode(178)
                        +' = '+AF.truth.chi2.toFixed(2) : ''),
             x0+2, yT0+2);
}

const sC=document.getElementById('sC');
function respanSlider(){
  const V=viewIdx();
  // if the toggle changed what is viewable, keep the user on the nearest
  // conductance rather than jumping
  if(V.indexOf(sel) < 0) sel = nearestViewable(posOf(sel));
  sC.value = String(posOf(sel));
  document.getElementById('n3').textContent=
    V.length+' model'+(V.length===1?'':'s')+' viewable of '+D.gate.C.length+' solved';
}
if(viewIdx().indexOf(sel)<0 && viewIdx().length) sel=viewIdx()[viewIdx().length-1];
respanSlider();
sC.addEventListener('input',()=>{
  // snap to the nearest viewable node, then put the thumb exactly on it, so
  // the thumb and the node marker on the panel above never disagree
  sel = nearestViewable(+sC.value);
  sC.value = String(posOf(sel));
  drawGate();drawChi();say();});
// arrow keys should step node to node, not by one part in a thousand
sC.addEventListener('keydown',e=>{
  const V=viewIdx(), j=V.indexOf(sel);
  if(e.key==='ArrowRight'||e.key==='ArrowUp'){ if(j<V.length-1){sel=V[j+1];} }
  else if(e.key==='ArrowLeft'||e.key==='ArrowDown'){ if(j>0){sel=V[j-1];} }
  else return;
  e.preventDefault(); sC.value=String(posOf(sel)); drawGate(); drawChi(); say();});
(function(){
  const P=document.getElementById('sP'), M=document.getElementById('sM');
  P.min=D.pet.phi[0]; P.max=D.pet.phi[1]; P.value=(D.pet.phi[0]+D.pet.phi[1])/2;
  M.min=D.pet.m[0];  M.max=D.pet.m[1];  M.value=(D.pet.m[0]+D.pet.m[1])/2;
})();
// INDICATIVE ONLY. Surface conductivity of clay minerals spans wide ranges
// and depends on pore water as well as mineralogy; these bands are a reading
// aid, not a lookup, and the data here cannot separate sigma_clay from the
// fraction in any case. The upper end matches [ceilings] sigma_clay_max.
function clayName(sc){
  return sc < 0.01 ? '(sand)'      : sc < 0.1 ? '(silt)'
       : sc < 0.3  ? '(kaolinite)' : sc < 1.0 ? '(illite)' : '(smectite)';
}
// Keep the three consistent. Moving sigma_clay or the fraction recomputes
// what clay carries; moving carries recomputes the fraction, because
// sigma_clay is the material property a reader is more likely to be
// asserting. sigma_bulk is the selected gate conductance over the window.
function sigbNow(){
  const C=D.gate.C[sel]; return C/D.thick;
}
// IMPOSSIBLE COMBINATIONS ARE BLOCKED, not silently clamped. The clay term
// is fraction x sigma_clay and it cannot exceed sigma_bulk -- clay cannot
// carry more conductivity than the formation has. The first version clamped
// only the `carries` slider, so a reader could leave sigma_clay and the
// fraction at values whose product was three times sigma_bulk while carries
// sat at its 95% stop, and the three no longer described one state.
//
// Now the slider being moved is clamped to the largest value the other two
// allow, and every slider's `max` is reset so the handle cannot be dragged
// into impossible territory at all. CARRIES_MAX is 95%, not 100%: a clay term
// equal to sigma_bulk leaves no conductance for water, which is not a state
// the transform can invert.
const CARRIES_MAX = 0.95, FRAC_MAX = 0.50;
function couple(from){
  const eCS=document.getElementById('sCS'), eCF=document.getElementById('sCF'),
        eK =document.getElementById('sK'),  sb=sigbNow();
  const prodMax = CARRIES_MAX * sb;                 // the most clay may carry
  let sc = Math.pow(10, +eCS.value), cf = (+eCF.value)/100;
  if(from==='K'){
    const prod=(+eK.value/100)*sb;
    cf = prod/Math.max(sc,1e-12);
    if(cf > FRAC_MAX){            // cannot be reached at this sigma_clay
      cf = FRAC_MAX;
      eK.value = Math.round(100*cf*sc/Math.max(sb,1e-12));
    }
    eCF.value = 100*cf;
  }else{
    if(from==='sCS' && cf > 0 && sc*cf > prodMax) sc = prodMax/cf;   // clamp sigma
    if(from==='sCF' && sc > 0 && sc*cf > prodMax) cf = prodMax/sc;   // clamp fraction
    eCS.value = Math.log10(Math.max(sc,1e-3));
    eCF.value = 100*cf;
    eK.value  = Math.round(100*sc*cf/Math.max(sb,1e-12));
  }
  // and move the stops, so the handles cannot go there in the first place
  const scNow = Math.pow(10, +eCS.value), cfNow = (+eCF.value)/100;
  eCF.max = Math.min(FRAC_MAX, prodMax/Math.max(scNow,1e-12))*100;
  eCS.max = Math.log10(Math.min(2.0, cfNow > 0 ? prodMax/cfNow : 2.0));
  eK.max  = Math.round(CARRIES_MAX*100);
}
for(const id of ['sP','sM']) document.getElementById(id).addEventListener('input',say);
document.getElementById('sK').addEventListener('input',()=>{couple('K');say();});
for(const id of ['sCS','sCF'])
  document.getElementById(id).addEventListener('input',()=>{couple(id);say();});
(function(){
  // TWO BUTTONS, EACH NAMING ITS OWN STATE. The single button showed the
  // label of the state it would switch TO, so the page read "lowest misfit"
  // while displaying the smoothest model -- the opposite of what it was doing.
  const bs=document.getElementById('bMs'), bl=document.getElementById('bMl'),
        h=document.getElementById('hM');
  const have=!!D.gate.ms;
  const nfb=have?D.gate.fb.reduce((a,b)=>a+b,0):0;
  function apply(){
    bs.classList.toggle('on',useSmooth); bl.classList.toggle('on',!useSmooth);
    bs.setAttribute('aria-pressed',String(useSmooth));
    bl.setAttribute('aria-pressed',String(!useSmooth));
    h.textContent = useSmooth && nfb
      ? nfb+' need a model rougher than '+String.fromCharCode(955)+String.fromCharCode(178)+' = 10'
      : '';
    respanSlider(); drawGate(); drawChi(); say();
  }
  if(have){
    bs.addEventListener('click',()=>{ if(!useSmooth){useSmooth=true; apply();} });
    bl.addEventListener('click',()=>{ if(useSmooth){useSmooth=false; apply();} });
    apply();
  } else {
    useSmooth=false; bs.disabled=true;
    bs.title='the smoothest model that fits is not available for this gate store';
    h.textContent='smoothest-model view unavailable';
    bl.classList.add('on'); bl.setAttribute('aria-pressed','true');
  }
})();

// ============================================= depth zoom and pan
// Wheel zooms about the depth under the cursor, drag pans, double-click
// resets. All three panels share ZV, so they stay on one axis. A panel
// showing a data-fit tab is not a depth view and is left alone.
//
// The limits: never below 1 m of visible column -- past that the log-spaced
// AEM cells are thicker than the view and the picture is meaningless -- and
// never outside 0 to the full column, so panning cannot leave the data.
const ZMIN_SPAN=1.0;
function depthPanel(cv){
  if(cv.id==='c1') return true;
  if(cv.id==='c2') return tab2==='wc';
  if(cv.id==='c3') return tab3==='cond';
  return false;
}
function plotRect(cv){
  const r=cv.getBoundingClientRect();
  return {x0:PAD.l, x1:r.width-PAD.r, y0:PAD.t, y1:r.height-PAD.b, r:r};
}
function zvSet(z0,z1){
  let a=Math.max(0,z0), b=Math.min(D.zmax,z1);
  if(b-a<ZMIN_SPAN){ const m=(a+b)/2; a=Math.max(0,m-ZMIN_SPAN/2); b=Math.min(D.zmax,a+ZMIN_SPAN); }
  ZV.z0=a; ZV.z1=b;
  const z=document.getElementById('zoomnote');
  if(z) z.textContent=(ZV.z0>0.001||ZV.z1<D.zmax-0.001)
    ? ('depth '+F(ZV.z0,1)+'\u2013'+F(ZV.z1,1)+' m \u00b7 double-click to reset') : '';
  redraw();
}
for(const id of ['c1','c2','c3']){
  const cv=document.getElementById(id); if(!cv) continue;
  cv.addEventListener('wheel',e=>{
    if(!depthPanel(cv)) return;
    e.preventDefault();
    const A=plotRect(cv), y=e.clientY-A.r.top;
    if(y<A.y0||y>A.y1) return;
    const dAt=dOfY(A,y);                       // hold this depth still
    const f=Math.exp((e.deltaY>0?1:-1)*0.18);  // out on scroll down
    const sp=Math.min(D.zmax, Math.max(ZMIN_SPAN, zvSpan()*f));
    const frac=(dAt-ZV.z0)/zvSpan();
    zvSet(dAt-frac*sp, dAt+(1-frac)*sp);
  },{passive:false});
  let drag=null;
  cv.addEventListener('mousedown',e=>{
    if(!depthPanel(cv)) return;
    const A=plotRect(cv); drag={y:e.clientY, z0:ZV.z0, z1:ZV.z1, A:A};
    cv.style.cursor='grabbing';
  });
  window.addEventListener('mousemove',e=>{
    if(!drag) return;
    const A=drag.A, perPx=(drag.z1-drag.z0)/(A.y1-A.y0);
    const dz=-(e.clientY-drag.y)*perPx;
    let a=drag.z0+dz, b=drag.z1+dz;
    if(a<0){ b-=a; a=0; }
    if(b>D.zmax){ a-=(b-D.zmax); b=D.zmax; }
    zvSet(a,b);
  });
  window.addEventListener('mouseup',()=>{ if(drag){drag=null; cv.style.cursor='';} });
  cv.addEventListener('dblclick',e=>{
    if(!depthPanel(cv)) return;
    e.preventDefault(); zvSet(0,D.zmax);
  });
}

// ============================================ Figure 5: data and fits, one panel
// AEM on the left, SNMR on the right, each with the observed data and its
// error bars, the POOLED MEDIAN MODEL's response, the true model's response,
// and normalised residuals beneath with the +-2 sigma band.
//
// The median model's response is not the median of the forwarded draws: the
// first is one model's prediction, the second is a percentile across
// predictions and corresponds to no model at all. Both are stored; this draws
// the first.
function fitPanel(g, X0, Y0, W, H, kind){
  const padL=46*FONTSCALE, padR=8, padT=10*FONTSCALE, gapV=10*FONTSCALE;
  const botH=Math.round(H*0.30), topH=H-botH-gapV-padT-22*FONTSCALE;
  const x0=X0+padL, x1=X0+W-padR;
  const yT0=Y0+padT, yT1=yT0+topH, yB0=yT1+gapV, yB1=yB0+botH;
  const AF=D.aemfit, FT=D.fit;
  let xs, obs, sig, pm, pt, chi2, n, xlab, xlog;
  if(kind==='aem'){
    if(!AF) return null;
    xs=AF.tlow.concat(AF.thigh); obs=AF.obs; sig=AF.sig;
    pm=AF.p50?AF.p50.pred:null; pt=AF.truth?AF.truth.pred:null;
    chi2=AF.p50?AF.p50.chi2:NaN; n=obs.length; xlab='time s'; xlog=true;
  } else {
    if(!FT||!FT.q) return null;
    xs=FT.q; obs=FT.V; sig=FT.sig; pm=FT.pmed||null; pt=FT.ptrue||null;
    chi2=FT.chi2med; n=obs.length; xlab='pulse moment A s'; xlog=true;
  }
  const lx=v=>Math.log10(Math.max(v,1e-30));
  const xmin=Math.min(...xs), xmax=Math.max(...xs);
  const X=v=>x0+((lx(v)-lx(xmin))/(lx(xmax)-lx(xmin)))*(x1-x0);
  const amin=Math.max(1e-20, Math.min(...obs.map(Math.abs))*0.5);
  const amax=Math.max(...obs.map(Math.abs))*2;
  const Y=v=>yT1-((lx(Math.max(Math.abs(v),amin))-lx(amin))/(lx(amax)-lx(amin)))*(yT1-yT0);

  g.fillStyle=GROUNDC(); g.fillRect(x0,yT0,x1-x0,yT1-yT0); g.fillRect(x0,yB0,x1-x0,yB1-yB0);
  g.strokeStyle=PAL().grid; g.lineWidth=1;
  g.font=FS(9.5)+'px ui-monospace,Menlo,Consolas,monospace';
  for(let e=Math.ceil(lx(xmin)); e<=Math.floor(lx(xmax)); e++){
    const x=X(Math.pow(10,e));
    g.beginPath(); g.moveTo(x,yT0); g.lineTo(x,yT1); g.stroke();
    g.beginPath(); g.moveTo(x,yB0); g.lineTo(x,yB1); g.stroke();
    g.fillStyle=css('--mute'); g.textAlign='center'; g.textBaseline='top';
    g.fillText('1e'+e, x, yB1+4*FONTSCALE);
  }
  for(let e=Math.ceil(lx(amin)); e<=Math.floor(lx(amax)); e++){
    const y=Y(Math.pow(10,e)); if(y<yT0||y>yT1) continue;
    g.strokeStyle=PAL().grid; g.beginPath(); g.moveTo(x0,y); g.lineTo(x1,y); g.stroke();
    g.fillStyle=css('--mute'); g.textAlign='right'; g.textBaseline='middle';
    g.fillText('1e'+e, x0-5, y);
  }
  // residual axis: +-2 sigma band
  // residuals of the ENVELOPE MEDIAN, which is a prediction the posterior
  // actually makes, not of the median model, whose misfit is an artefact of
  // averaging profiles
  const base = (kind==='aem')
    ? (AF.env ? AF.env.md : (AF.p50?AF.p50.pred:null))
    : (FT.env ? FT.env.md : (FT.p50 || pm));
  const rres = base ? obs.map((v,i)=>(v-base[i])/sig[i])
                    : (kind==='aem' ? (AF.p50?AF.p50.res:[]) : []);
  const rhi=Math.max(3, Math.ceil(Math.max(...rres.map(Math.abs))));
  const R=v=>yB0+((rhi-v)/(2*rhi))*(yB1-yB0);
  g.save(); g.globalAlpha=0.5; g.fillStyle=PAL().grid;
  g.fillRect(x0,R(2),x1-x0,R(-2)-R(2)); g.restore();
  g.strokeStyle=PAL().faint; g.beginPath(); g.moveTo(x0,R(0)); g.lineTo(x1,R(0)); g.stroke();

  // observed with error bars
  g.strokeStyle=PAL().tru; g.lineWidth=1.1;
  for(let i=0;i<n;i++){
    const x=X(xs[i]);
    g.beginPath(); g.moveTo(x,Y(obs[i]-sig[i])); g.lineTo(x,Y(obs[i]+sig[i])); g.stroke();
    g.beginPath(); g.arc(x,Y(obs[i]),2.0,0,6.284); g.fillStyle=PAL().tru; g.fill();
  }
  const seg = kind==='aem' ? [[0,AF.nlow],[AF.nlow,n]] : [[0,n]];
  // THE PREDICTED ENVELOPE IS THE FIT. p05 to p95 of the forwarded draws, so
  // the figure asks whether the data lie inside what the posterior predicts
  // rather than whether one summary model happens to fit.
  const env = kind==='aem'
    ? (AF.env ? {lo:AF.env.lo, hi:AF.env.hi} : null)
    : (FT.env ? {lo:FT.env.lo, hi:FT.env.hi} : null);
  if(env){
    g.save(); g.globalAlpha=0.30; g.fillStyle=PAL().p50;
    for(const [a,b] of seg){
      g.beginPath();
      for(let i=a;i<b;i++){ const x=X(xs[i]),y=Y(env.hi[i]); i===a?g.moveTo(x,y):g.lineTo(x,y); }
      for(let i=b-1;i>=a;i--){ g.lineTo(X(xs[i]),Y(env.lo[i])); }
      g.closePath(); g.fill();
    }
    g.restore();
  }
  if(pt){ g.strokeStyle=HLCOL().hi; g.lineWidth=1.8; g.setLineDash([7,4]);
    for(const [a,b] of seg){ g.beginPath();
      for(let i=a;i<b;i++){const x=X(xs[i]),y=Y(pt[i]); i===a?g.moveTo(x,y):g.lineTo(x,y);} g.stroke(); }
    g.setLineDash([]); }
  // PALE GREY DOTTED. The cell-by-cell median is not a posterior sample and
  // does not fit; drawn in the band's colour it read as the fit.
  if(pm){ g.save(); g.strokeStyle=isLight()?'#9aa5ad':'#7b8891';
    g.lineWidth=1.1; g.setLineDash([2,3]);
    for(const [a,b] of seg){ g.beginPath();
      for(let i=a;i<b;i++){const x=X(xs[i]),y=Y(pm[i]); i===a?g.moveTo(x,y):g.lineTo(x,y);} g.stroke(); }
    g.restore(); }
  // residual points
  for(let i=0;i<n;i++){
    const x=X(xs[i]), y=R(Math.max(-rhi,Math.min(rhi,rres[i])));
    g.strokeStyle=PAL().faint; g.beginPath(); g.moveTo(x,R(0)); g.lineTo(x,y); g.stroke();
    g.beginPath(); g.arc(x,y,2.2,0,6.284);
    // amber, NOT magenta: magenta is the true model in the panel above
    g.fillStyle = Math.abs(rres[i])>2 ? HLCOL().lo : PAL().p50; g.fill();
  }
  g.strokeStyle=css('--line'); g.lineWidth=1;
  g.strokeRect(x0,yT0,x1-x0,yT1-yT0); g.strokeRect(x0,yB0,x1-x0,yB1-yB0);
  g.fillStyle=css('--mute'); g.textAlign='right'; g.textBaseline='middle';
  g.fillText('+'+rhi, x0-5, R(rhi)); g.fillText('0', x0-5, R(0)); g.fillText('-'+rhi, x0-5, R(-rhi));
  g.textAlign='right'; g.textBaseline='top'; g.fillText(xlab, x1, yB1+17*FONTSCALE);
  g.save(); g.translate(X0+11*FONTSCALE,(yT0+yT1)/2); g.rotate(-Math.PI/2);
  g.textAlign='center'; g.textBaseline='middle';
  g.fillText(kind==='aem'?'dB/dt  V/Am^2':'amplitude  V',0,0); g.restore();
  g.save(); g.translate(X0+11*FONTSCALE,(yB0+yB1)/2); g.rotate(-Math.PI/2);
  g.textAlign='center'; g.textBaseline='middle';
  g.fillText('residual  '+String.fromCharCode(963),0,0); g.restore();
  return {chi2:chi2, n:n, over:rres.filter(v=>Math.abs(v)>2).length};
}

// ====================================================== SVG recording context
// A 2D context that records instead of rasterising, so the SAME draw calls
// that make the PNG make a vector copy. The drawing code uses nineteen canvas
// methods, all paths and text -- no gradients, no images -- which is why this
// is a shim and not a second renderer. A second renderer would drift; this
// cannot, because it never sees the figures, only the calls they make.
//
// Transforms are handled by NESTING GROUPS rather than baking coordinates:
// translate and rotate each open a <g transform=...>, save records the depth
// and restore closes back to it. That keeps rotated axis labels correct
// without transforming every point by hand.
"""  * SVGCTX *  raw"""

function exportFigure(view, theme, withCaption, fmt){
  fmt = fmt || 'png';
  const root=document.documentElement, prev=root.getAttribute('data-theme');
  root.setAttribute('data-theme', theme);
  FIGEXPORT=true; FIG3OVERRIDE=(view==='datafit');
  // 7 pt floor at 180 mm: see FS. The key is rebuilt because its swatch
  // colours are resolved from the theme that is about to be drawn.
  const prevFS=FONTSCALE; FONTSCALE=1.55;
  try{ buildKey(); }catch(e){}
  try{
    const pad=12, gap=10;
    const ph = view==='misfit' ? 200 : 430;
    const nPan = view==='depth' ? 3 : 1;
    const showKey = (view==='depth' || view==='datafits');
    const capH = withCaption ? 15 : 0;
    // room for up to two key rows at the scaled font
    const keyH = showKey ? Math.round(30*FONTSCALE) : 0;
    const cssW = FIG_CSSW;
    const cssH = pad + ph + (keyH?gap+keyH:0) + (capH?6+capH:0) + pad;
    // WHITE, not the page's --bg. The page ground is a pale grey that reads
    // as a tint on a printed page; a figure's margin should be the paper.
    const ground = theme==='light' ? '#ffffff' : '#0b0d10';
    let cv=null, g;
    if(fmt==='svg'){
      g=new SVGCtx(cssW,cssH,ground);
    } else {
      cv=document.createElement('canvas');
      cv.width=Math.round(cssW*FIG_SCALE); cv.height=Math.round(cssH*FIG_SCALE);
      g=cv.getContext('2d');
      g.setTransform(FIG_SCALE,0,0,FIG_SCALE,0,0);
      g.fillStyle=ground; g.fillRect(0,0,cssW,cssH);
    }

    const innerW=cssW-2*pad;
    const pw = nPan===3 ? (innerW-2*gap)/3 : innerW;
    // datafits composes the two fit panels side by side itself, so it is not
    // a list of panel draw functions like the others
    if(view==='datafits'){
      const innerW2=cssW-2*pad, half=(innerW2-gap)/2;
      const rA=fitPanel(g, pad, pad, half, ph, 'aem');
      const rS=fitPanel(g, pad+half+gap, pad, half, ph, 'snmr');
      g.font='bold '+FS(11)+'px ui-monospace,Menlo,Consolas,monospace';
      g.fillStyle=css('--mute'); g.textAlign='left'; g.textBaseline='top';
      g.fillText('a', pad+3, pad+3); g.fillText('b', pad+half+gap+3, pad+3);
      window.__fitfacts = {
        aem: rA ? {chi2:rA.chi2, n:rA.n, over:rA.over} : null,
        snmr: rS ? {chi2:rS.chi2, n:rS.n, over:rS.over} : null };
    }
    const fns = view==='depth' ? [drawAEM, draw2, drawGate]
              : view==='datafit' ? [drawAemFit]
              : view==='datafits' ? []
              : [drawChi];
    fns.forEach((fn,i)=>{
      const x=pad+i*(pw+gap), y=pad;
      g.save(); g.translate(x,y); g.beginPath(); g.rect(0,0,pw,ph); g.clip();
      fn({g:g,w:pw,h:ph});
      g.restore();
      if(nPan===3){
        g.save(); g.fillStyle=css('--mute');
        g.font='bold '+FS(11)+'px ui-monospace,Menlo,Consolas,monospace';
        g.textAlign='left'; g.textBaseline='top';
        g.fillText('abc'[i], x+3, y+3); g.restore();
      }
    });

    if(showKey){
      // WRAPS. The canvas key laid items left to right with no wrap, so the
      // last entry ran off the 180 mm edge once the fonts were scaled to the
      // 7 pt floor. Rows are measured first and the figure grows to fit.
      g.font=FS(9.5)+'px ui-monospace,Menlo,Consolas,monospace';
      g.textBaseline='middle'; g.textAlign='left';
      const items = (view==='datafits')
        ? [{label:'observed, bars are 1 sigma', fill:PAL().tru},
           {label:'predicted p05-p95 over the draws', fill:PAL().p50},
           {label:'cell-by-cell median model, dotted', fill:isLight()?'#9aa5ad':'#7b8891'},
           {label:'true model', fill:HLCOL().hi},
           {label:'residual beyond 2 sigma', fill:HLCOL().lo},
           {label:'shaded residual band is +-2 sigma', fill:PAL().grid}]
        : keyItems();
      const avail=cssW-2*pad, rowh=Math.round(14*FONTSCALE);
      const rows=[[]]; let wln=0;
      for(const it of items){
        const iw=(it.fill?12:0)+g.measureText(it.label).width+16;
        if(wln+iw>avail && rows[rows.length-1].length){ rows.push([]); wln=0; }
        rows[rows.length-1].push({it:it, w:iw}); wln+=iw;
      }
      let ky=pad+ph+gap;
      for(const row of rows){
        let kx=pad;
        for(const e of row){
          const it=e.it;
          if(it.fill){
            if(it.hollow){ g.strokeStyle=it.ring; g.lineWidth=1.6;
              g.beginPath(); g.arc(kx+4,ky+rowh/2,3.6,0,6.284); g.stroke(); }
            else { g.fillStyle=it.fill; g.fillRect(kx,ky+rowh/2-4,9,4); }
            kx+=12;
          }
          g.fillStyle=css('--mute'); g.fillText(it.label,kx,ky+rowh/2);
          kx+=e.w-12;
        }
        ky+=rowh;
      }
    }

    // NO FOOTER IN THE IMAGE. The provenance belongs in the caption notes
    // file, and no internal column name may appear on the figure at all.
    if(false && withCaption){
      const cy=cssH-pad-capH/2;
      g.font=FS(8.5)+'px ui-monospace,Menlo,Consolas,monospace';
      g.fillStyle=css('--mute'); g.textAlign='left'; g.textBaseline='middle';
      g.fillText((D.col||'')+'  '+view+'  C = '+F(D.gate.C[sel],4)+' S  '+
                 (useSmooth?'smoothest that fits':'lowest misfit')+
                 '   source '+(D.col?('report_'+D.col+'_uniform.json'):'report.json')+
                 '   built '+D.gen, pad, cy);
    }

    const stem=(D.col||'col')+'_'+view+'_C'+F(D.gate.C[sel],4).replace('.','p')+
               (theme==='light'?'_light':'');
    const grab=(blob,name)=>{
      const u=URL.createObjectURL(blob);
      const a=document.createElement('a'); a.href=u; a.download=name;
      document.body.appendChild(a); a.click(); a.remove();
      setTimeout(()=>URL.revokeObjectURL(u),3000);
    };
    if(fmt==='svg'){
      const txt=g.toSVG();
      // HEADLESS CANNOT DOWNLOAD RELIABLY. The exporter reads the SVG out of
      // the DOM instead, so the command line and the button produce the same
      // bytes from the same draw calls.
      let ta=document.getElementById('svgout');
      if(!ta){ ta=document.createElement('textarea'); ta.id='svgout';
               ta.style.display='none'; document.body.appendChild(ta); }
      // textContent, NOT value: assigning .value changes the element's state
      // but not its serialised markup, so --dump-dom saw an empty textarea.
      ta.textContent=txt; ta.value=txt;
      if(!new URLSearchParams(location.search).get('export'))
        grab(new Blob([txt],{type:'image/svg+xml'}), stem+'.svg');
    } else if(new URLSearchParams(location.search).get('export')){
      // HEADLESS PATH. The PNG has to come from this same composed canvas,
      // not from a screenshot of the live page: the page's own layout is a
      // different height, so a screenshot and the SVG would disagree. The
      // data URL is left in the DOM for the exporter to decode.
      let d=document.getElementById('pngout');
      if(!d){ d=document.createElement('textarea'); d.id='pngout';
              d.style.display='none'; document.body.appendChild(d); }
      const u=cv.toDataURL('image/png');
      d.textContent=u; d.value=u;
    } else {
      cv.toBlob(b=>grab(b, stem+'.png'),'image/png');
    }
  } finally {
    FIGEXPORT=false; FIG3OVERRIDE=false; FONTSCALE=prevFS;
    try{ buildKey(); }catch(e){}
    if(prev===null) root.removeAttribute('data-theme'); else root.setAttribute('data-theme',prev);
    redraw();
  }
}
// ---- headless export: ?export=<view>&theme=<dark|light>&fmt=<png|svg|both>
// The command-line exporter drives THIS, so a figure built in a script and a
// figure built by the button are the same bytes from the same draw calls.
// document.title carries the caption facts back out.
function captionFacts(view){
  const V=viewIdx(), nTrial=D.gate.C.length;
  const adm=D.gate.C.filter((c,i)=>D.gate.adm[i]).length;
  const rough=D.gate.fb?D.gate.fb.reduce((a,b)=>a+b,0):0;
  const f=[];
  f.push('column='+(D.col||'?'));
  f.push('view='+view);
  f.push('gate='+(D.gate.src||'?'));
  f.push('snmr_run='+(D.snmr_run||'?'));
  // aem_dirs is a STRING of space-separated folders, not an array
  f.push('aem_runs='+String(D.aem_dirs||'?').trim().split(/\s+/).join('+'));
  f.push('window='+D.win[0]+'-'+D.win[1]+'m');
  f.push('conductances_tested='+nTrial);
  f.push('admissible_any_model='+adm);
  f.push('models_drawn='+V.length+' (smoothest rung that fits, lambda2>=1e-2)');
  f.push('needing_rougher_than_lam2_10='+rough);
  f.push('selected_C='+F(D.gate.C[sel],4)+'S');
  f.push('model_shown='+(useSmooth?'smoothest that fits':'lowest misfit'));
  f.push('threshold_abs='+D.tabs.toFixed(2)+' (N='+D.ndata+')');
  f.push('depth_axis='+F(ZV.z0,1)+'-'+F(ZV.z1,1)+'m');
  f.push('aem_hist=binned per cell, counts not smoothed');
  f.push('snmr_draws='+(D.snmr.ndraw||'?')+' over '+(D.snmr.nens||'?')+' ensembles');
  if(D.fit) f.push('snmr_chi2n_within_kernel='+(D.fit.chi2n_inv!==null&&isFinite(D.fit.chi2n_inv)?D.fit.chi2n_inv.toFixed(2):'n/a'));
  if(view==='datafits' && window.__fitfacts){
    const ff=window.__fitfacts;
    // chi2/N for the three things the panel draws: the DRAWS behind the
    // band, the cell-by-cell median model, and the true model. Within a
    // panel all three go through the same forward, so they compare.
    const qn=(a,p)=>{ if(!a||!a.length) return NaN;
      const i=(a.length-1)*p, lo=Math.floor(i), hi=Math.ceil(i);
      return a[lo]+(a[hi]-a[lo])*(i-lo); };
    if(ff.aem){
      const N=ff.aem.n, dc=(D.aemfit&&D.aemfit.drawchi)||[];
      // the AEM band rests on the SUBSAMPLED draws aem_posterior.jld2 keeps
      // (30 per folder), not the full chain. Say so, or the band looks like
      // the whole posterior.
      if(dc.length) f.push('a_draws_chi2n p05/p50/p95='+
        (qn(dc,0.05)/N).toFixed(2)+'/'+(qn(dc,0.50)/N).toFixed(2)+'/'+
        (qn(dc,0.95)/N).toFixed(2)+' over '+dc.length+' stored draws (subsampled, 30 per ensemble)');
      f.push('a_median_model_chi2n='+(ff.aem.chi2/N).toFixed(3));
      if(D.aemfit&&D.aemfit.truth)
        f.push('a_true_model_chi2n='+(D.aemfit.truth.chi2/N).toFixed(3));
      f.push('a_N='+N+', '+ff.aem.over+' gates beyond 2 sigma');
    }
    if(ff.snmr){
      const N=ff.snmr.n, iv=D.fit?D.fit.inv:null;
      if(iv){
        f.push('b_draws_chi2n p05/p50/p95='+
          (qn(iv.draws,0.05)/N).toFixed(2)+'/'+(qn(iv.draws,0.50)/N).toFixed(2)+'/'+
          (qn(iv.draws,0.95)/N).toFixed(2)+' over '+iv.draws.length+' draws');
        f.push('b_median_model_chi2n='+(iv.med/N).toFixed(3)+
               ' (inversion kernel), '+(ff.snmr.chi2/N).toFixed(3)+' (generating kernel)');
        // THE TRUE MODEL NEEDS BOTH NUMBERS. Through the kernel that made the
        // data it is the noiseless data and fits at well under 1. Through the
        // kernel the draws were inverted with it is 50-odd, because the
        // inversion absorbed the kernel error into theta. That gap is kernel
        // error, not misfit, and quoting either number alone misleads.
        f.push('b_true_model_chi2n='+(iv.tru/N).toFixed(3)+
               ' (inversion kernel), '+
               (D.fit.chi2tru_gen!==null&&isFinite(D.fit.chi2tru_gen)
                  ? (D.fit.chi2tru_gen).toFixed(3) : 'n/a')+' (generating kernel)');
        f.push('b_band_and_draws_use_the_inversion_kernel; the true-model line uses the generating kernel');
      } else {
        f.push('b_median_model_chi2n='+(ff.snmr.chi2/N).toFixed(3)+' (generating kernel)');
      }
      f.push('b_N='+N+', '+ff.snmr.over+' moments beyond 2 sigma');
    }
  }
  f.push('built='+D.gen);
  return f.join(' | ');
}
(function(){
  const q=new URLSearchParams(location.search), ev=q.get('export');
  if(!ev) return;
  const th=q.get('theme')||'dark', fm=q.get('fmt')||'png';
  // the view decides which tabs must be open, because the export takes the
  // page's current state
  if(ev==='datafit'){ setTab3('fit'); }
  if(ev==='depth'){ setTab3('cond'); setTab(tab2); }
  setTimeout(()=>{
    if(fm==='both'){ exportFigure(ev,th,true,'png'); setTimeout(()=>exportFigure(ev,th,true,'svg'),600); }
    else exportFigure(ev,th,true,fm);
    // after the draw, so datafits can report the chi2 it measured
    setTimeout(()=>{ document.title='FACTS '+captionFacts(ev); }, 300);
  }, 250);
})();

document.getElementById('bF').addEventListener('click',()=>{
  const v=document.getElementById('fV').value, t=document.getElementById('fT').value,
        c=document.getElementById('fCap').checked, f=document.getElementById('fF').value;
  if(f==='both'){ exportFigure(v,t,c,'png'); setTimeout(()=>exportFigure(v,t,c,'svg'),400); }
  else exportFigure(v,t,c,f);
});

document.getElementById('bC').addEventListener('click',()=>{
  const text=csv(), ta=document.getElementById('ta');
  ta.value=text; ta.hidden=false; document.getElementById('bS').hidden=false;
  try{
    const u=URL.createObjectURL(new Blob([text],{type:'text/csv'}));
    const a=document.createElement('a'); a.href=u; a.download='report_'+(D.col||'col')+'_data.csv';
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(()=>URL.revokeObjectURL(u),2000);
  }catch(e){}
});
document.getElementById('bS').addEventListener('click',()=>{
  const ta=document.getElementById('ta'); ta.focus(); ta.select();});

document.getElementById('prov').innerHTML =
  'AEM '+D.aem.src+' &times;'+D.aem.nens+', '+D.aem.ndraw.toLocaleString()+' draws &middot; '+
  'SNMR '+D.snmr.src+', '+D.snmr.ndraw.toLocaleString()+' draws'+
  (D.snmr.note ? ' <span class="flag">'+D.snmr.note+'</span>' : '')+' &middot; '+
  'gate '+D.gate.src+', '+Math.pow(10,D.mb[0]).toPrecision(2)+'&ndash;'+
  Math.pow(10,D.mb[1]).toPrecision(2)+' S/m'+
  (D.gate.verified===false ? ' <span class="flag">not verified: '+(D.gate.vnote||'see the run log')+'</span>' : '')+' &middot; '+
  // which config the porosity, cementation, mg/L per S/m and clay ceiling
  // came from. Flagged when a field page is quoting a synthetic column.
  'petrophysics '+D.pet.src+
  (D.notruth && /^synth_/.test(D.pet.src)
     ? ' <span class="flag">synthetic column, not this survey</span>' : '')+
  ' &middot; '+D.gen;
document.getElementById('n1').textContent=D.aem.ndraw.toLocaleString()+' draws';
function setTab(which){
  tab2=which;
  const a=document.getElementById('t2a'), b=document.getElementById('t2b');
  a.classList.toggle('on',which==='wc'); b.classList.toggle('on',which==='fit');
  a.setAttribute('aria-pressed',String(which==='wc'));
  b.setAttribute('aria-pressed',String(which==='fit'));
  document.getElementById('n2').textContent = which==='wc'
    ? D.snmr.ndraw.toLocaleString()+' draws'
    : (D.fit ? D.fit.q.length+' gates, '+D.fit.src : 'no data file');
  draw2();
}
document.getElementById('t2a').addEventListener('click',()=>setTab('wc'));
document.getElementById('t2b').addEventListener('click',()=>setTab('fit'));
if(!D.fit) document.getElementById('t2b').disabled=true;

// ---- the gate panel's Data fit tab -------------------------------------
// Same shape as the SNMR one: observed decays with noise bars and the
// selected model's response above, residuals in sigma below with the +-1
// band. It follows the slider, so stepping through conductance shows what
// each model does to the data rather than only what it looks like in depth.
function setTab3(which){
  tab3=which;
  const a=document.getElementById('t3a'), b=document.getElementById('t3b');
  a.classList.toggle('on',which==='cond'); b.classList.toggle('on',which==='fit');
  a.setAttribute('aria-pressed',String(which==='cond'));
  b.setAttribute('aria-pressed',String(which==='fit'));
  refresh();
}
document.getElementById('t3a').addEventListener('click',()=>setTab3('cond'));
document.getElementById('t3b').addEventListener('click',()=>setTab3('fit'));
if(D.noladder){
  // A field profile keeps one model per node under adaptive damping, so there
  // is no lambda^2 ladder and nothing for this pair to switch between. Left
  // enabled it looked broken; disabled with a reason it states a fact about
  // the solver.
  useSmooth=false;
  for(const id of ['bMs','bMl']){
    const b=document.getElementById(id); if(!b) continue;
    b.disabled=true; b.classList.remove('on'); b.setAttribute('aria-pressed','false');
    b.title='this solver keeps one model per node (adaptive damping), '+
            'so there is no smoothing ladder to choose from';
  }
}
if(!D.aemfit) document.getElementById('t3b').disabled=true;
if(FIGMODE==='aemfit' && D.aemfit) setTab3('fit');
document.getElementById('n2').textContent=D.snmr.ndraw.toLocaleString()+' draws';

document.getElementById('colname').textContent = D.colname || '';
['a','b','c'].forEach((t,n)=>{const p=document.querySelectorAll('.pan')[n];
  if(p) p.setAttribute('data-letter',t);});
function buildKey(){ document.getElementById('key').innerHTML=
  '<span><i style="background:'+PAL().p50+'"></i>median</span>'+
  '<span><i style="background:'+PAL().ptl+';height:3px"></i>p05 p95 dashed</span>'+
  '<span><i style="background:'+PAL().tru+';outline:1px solid '+css('--rule')+'"></i>true</span>'+
  '<span><i style="background:'+HLCOL().lo+';height:3px"></i>lowest allowed, dotted</span>'+
  '<span><i style="background:'+HLCOL().hi+';height:3px"></i>upper edge, dashed</span>'+
  '<span><i style="background:'+PAL().fam+'"></i>other allowed models</span>'+
  (FIGLIKE()?'':'<span><i style="background:transparent;border:1.6px solid '+PAL().lim+';outline:1px solid '+css('--rule')+';height:8px;width:8px;border-radius:50%"></i>on a stated limit</span>')+
  '<span>window '+D.win[0]+'&ndash;'+D.win[1]+' m</span>'; }
buildKey();

redraw();
let t=null;
addEventListener('resize',()=>{clearTimeout(t);t=setTimeout(redraw,120);});
try{
  const mq=matchMedia('(prefers-color-scheme:dark)');
  const onTheme=()=>setTimeout(redraw,30);
  mq.addEventListener ? mq.addEventListener('change',onTheme) : mq.addListener(onTheme);
}catch(e){}
})();
</script>
"""

mkpath(dirname(OUTF))
# PAGE carries <title> + <style> and then the markup. For a standalone file
# the first part belongs in <head> and the rest in <body>, so it is split at
# the end of the style block rather than emitted as one run of tag soup.
# The <title> was hardcoded "Test One, Depth by Depth" on every page, so all
# four columns' pages carried test one's name in the tab and the window title.
# It now comes from --name, like everything else that identifies the column.
# The banner is emitted from the ARTEFACT's flag, not from a switch on this
# tool's command line: there is then no way to draw an unverified band as a
# verified one by forgetting a flag.
# NO BANNER. Ruled by the user 4 Dec 2026: the red block at the top of the page
# "creates a mess". The verification state is still on the page -- as one line
# in the provenance text under the title, from the artefact's own flag -- so a
# page built from an unverified gate still says so; it just does not shout.
const BANNER = ""
const PAGETITLED = replace(replace(PAGE, "__PAGETITLE__" => COLNAME),
                           "__BANNER__" => BANNER)
let i = findfirst("</style>", PAGETITLED)
    i === nothing && error("PAGE has no </style>; cannot split head from body")
    headpart = PAGETITLED[1:last(i)]
    bodypart = PAGETITLED[last(i)+1:end]
    # Write and VALIDATE the JSON before the page, so the page can only ever
    # embed a payload that parsed.
    JSONSTR = json_payload()
    JSONF = replace(OUTF, r"\.html$" => ".json")
    open(JSONF, "w") do f; print(f, JSONSTR); end
    let chk = read(`python3 -c "import json,sys; json.load(open(sys.argv[1])); print('ok')" $JSONF`, String)
        strip(chk) == "ok" || error("report JSON did not parse: $JSONF")
    end
    @printf("wrote %s  (%.1f kB, valid JSON)\n", relpath(JSONF, ROOT), filesize(JSONF)/1024)

    open(OUTF, "w") do f
        if !FRAGMENT
            print(f, "<!doctype html>\n<html lang=\"en\">\n<head>\n",
                     "<meta charset=\"utf-8\">\n",
                     "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n")
            print(f, headpart, "\n</head>\n<body>\n", bodypart)
        else
            print(f, PAGETITLED)
        end
        print(f, "\n<script>\nconst D=", JSONSTR, ";\n</script>\n")
        print(f, SCRIPT)
        FRAGMENT || print(f, "\n</body>\n</html>\n")
    end
end
@printf("\nwrote %s  (%.1f KB, %s)\n", OUTF, filesize(OUTF) / 1024,
        FRAGMENT ? "body fragment" : "standalone document")
