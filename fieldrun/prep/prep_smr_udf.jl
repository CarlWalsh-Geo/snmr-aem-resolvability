# prep_smr_udf.jl -- the Upper Darling Floodplain SMR delivery as fieldrun SNMR inputs.
#
#   julia --project=. fieldrun/prep/prep_smr_udf.jl --meta <sheet.csv> --src <"UDF SMR" dir> --out <dir>
#         [--emi cancelled|uncancelled|sheet] [--sites SMR_UD21,SMR_UD24]
#
# UDF is not laid out like Birrindudu, so prep_smr.jl does not read it. Here the
# SITE TABLE is the operator's metadata sheet ("SMR_metadata - to load in April
# 2024.xlsx", exported to CSV by the caller: Julia has no Excel reader in this
# project), with one row per site:
#
#   Field_ID, pathname, gmr_inv_path, easting, northing, zone, azimuth,
#   bo_inc_angle_deg, declination, bo_dec_angle_deg, coil_diameter,
#   detect_coil, noise_coil, pulse_sequence, pulse_width, year
#
# -- the same columns as Neil's udf_realdata/udf_meta.csv, which the two-site
# example was cut from. `pathname` is a Windows path into the operator's own
# copy; only its FILE NAME is used, and it is looked up in
#
#   <src>/<folder>/Processed/<file>.mat
#
# where <folder> is the site folder: its name starts with Field_ID followed by
# "_", "ALT" or nothing (SMR_UD21_70ms_2385hz_5p5uF_Tx1Ref0, SMR_UD05ALT_...,
# SMR_UD09). SMR_UD25 has TWO folders (2372 and 2373 Hz); the one holding the
# named file wins.
#
# --emi WHICH FILE (default "cancelled"):
#   cancelled    the reference-loop EMI-cancelled file: the sheet's file with
#                "_noemi" removed from its name
#   uncancelled  its "_noemi" twin
#   sheet        exactly the file the sheet names -- the operator's per-site
#                choice. At sites with no reference loop (noise_coil = 0,
#                folders "..._Ref0") that is already the _noemi file. This is
#                what Neil's UDF runs used (udf_example: SMR_UD21_noemi,
#                SMR_UD24_harmonic_removed_noemi).
# A site whose asked-for file is not on the drive is SKIPPED and listed, with
# two exceptions, both printed:
#   * "<name>.mat_noemi" is read as "<name>_noemi.mat" (SMR_UD42's only product
#     carries the suffix after the extension) and copied under the right name;
#   * under --emi sheet, a site whose named file is missing takes its twin
#     (SMR_UD42: the sheet names the cancelled file, only the uncancelled exists).
#
# Writes, under --out (the layout prep_smr.jl writes, so the stages read both):
#   snmr_metadata.csv          the 14 columns udf_smr.jl reads + provenance
#   snmr/<Field_ID>_<file>.mat copied byte for byte
#
# The AEM side (the SMR <-> AEM pairing and the per-site soundings) is
# utils/field_prep/, from the navigation index udf_nav.py writes.

using Printf, DelimitedFiles

function parse_args(a)
    d = Dict{String,String}(); i = 1
    while i <= length(a)
        startswith(a[i], "--") && i < length(a) || error("usage: --meta <csv> --src <dir> --out <dir> [--emi cancelled|uncancelled|sheet] [--sites A,B]")
        d[a[i][3:end]] = a[i+1]; i += 2
    end
    all(haskey(d, k) for k in ("meta", "src", "out")) || error("--meta, --src and --out are required")
    get(d, "emi", "cancelled") in ("cancelled", "uncancelled", "sheet") ||
        error("--emi must be cancelled, uncancelled or sheet")
    d
end

# isdir() on each entry, not the directory entry's type: the NTFS drive's macOS
# driver reports some folders with no type (see prep_smr.jl, allfiles).
subdirs(d) = sort([f for f in readdir(d) if !startswith(f, ".") && isdir(joinpath(d, f))])

# `name` in `dir`, or its misnamed form: SMR_UD42's uncancelled product is
# "SMR_UD42_processed.mat_noemi", the suffix after the extension
function onfile(dir, name)
    p = joinpath(dir, name)
    isfile(p) && return p
    alt = joinpath(dir, replace(name, r"_noemi\.mat$"i => ".mat_noemi"))
    alt != p && isfile(alt) ? alt : p
end

# the sheet's text as written ("100.0" -> "100"), never re-printed from a Float64
numstr(x) = (s = strip(x); v = tryparse(Float64, s);
             v !== nothing && isinteger(v) && abs(v) < 1e15 ? string(Int(v)) : s)

function main(args)
    A = parse_args(args)
    emi = get(A, "emi", "cancelled")
    src, out = A["src"], A["out"]
    raw, hdr = readdlm(A["meta"], ',', String; header = true)
    ci = Dict(strip(h) => i for (i, h) in enumerate(vec(hdr)))
    need = ["Field_ID", "pathname", "easting", "northing", "zone", "azimuth", "bo_inc_angle_deg",
            "declination", "bo_dec_angle_deg", "coil_diameter", "detect_coil", "noise_coil",
            "pulse_sequence", "pulse_width", "year"]
    miss = setdiff(need, keys(ci)); isempty(miss) || error("$(A["meta"]) lacks columns: $(join(miss, ", "))")
    col(i, k) = strip(raw[i, ci[k]])
    want = haskey(A, "sites") ? String.(split(A["sites"], ',')) : nothing
    folders = subdirs(src)

    mkpath(joinpath(out, "snmr"))
    rows = Vector{Vector{String}}(); skipped = String[]
    for i in axes(raw, 1)
        fid = col(i, "Field_ID")
        want !== nothing && fid ∉ want && continue
        pn = col(i, "pathname")
        if isempty(pn)
            println("  $fid: SKIPPED, the sheet names no file"); push!(skipped, fid); continue
        end
        sheetf = last(split(pn, '\\'))
        base = replace(sheetf, r"_noemi\.mat$"i => ".mat")
        target = emi == "sheet" ? sheetf : emi == "cancelled" ? base : replace(base, r"\.mat$"i => "_noemi.mat")
        cand = filter(d -> occursin(Regex("^" * replace(fid, r"([^A-Za-z0-9])" => s"\\\1") * "(\$|_|ALT)"), d), folders)
        isempty(cand) && (println("  $fid: SKIPPED, no site folder"); push!(skipped, fid); continue)
        # --emi sheet: the operator's file is missing but its twin is there
        # (SMR_UD42 has only the uncancelled product): take the twin, loudly
        if emi == "sheet" && !any(d -> isfile(onfile(joinpath(src, d, "Processed"), target)), cand)
            twin = occursin(r"_noemi\.mat$"i, target) ? base : replace(base, r"\.mat$"i => "_noemi.mat")
            if any(d -> isfile(onfile(joinpath(src, d, "Processed"), twin)), cand)
                println("  $fid: note -- the sheet's $target is not on the drive; using its twin $twin")
                target = twin
            end
        end
        hit = filter(d -> isfile(onfile(joinpath(src, d, "Processed"), target)), cand)
        if length(hit) != 1
            have = [joinpath(d, "Processed", f) for d in cand if isdir(joinpath(src, d, "Processed"))
                    for f in readdir(joinpath(src, d, "Processed")) if endswith(lowercase(f), ".mat")]
            println("  $fid: SKIPPED, $(isempty(hit) ? "no" : "$(length(hit))x") $target; ",
                    isempty(have) ? "no processed .mat at all" : "has " * join(have, ", "))
            push!(skipped, fid); continue
        end
        folder = only(hit)
        mf = onfile(joinpath(src, folder, "Processed"), target)
        basename(mf) == target || println("  $fid: note -- $target is misnamed on the drive as $(basename(mf)); copied under the right name")
        dst = joinpath(out, "snmr", fid * "_" * replace(replace(target, "&" => "and"), r"\s+" => "_"))
        # earlier copies first: udf_matfile picks among everything prefixed
        # with the site, and SMR_UD1 must not catch SMR_UD10..19
        for f in readdir(joinpath(out, "snmr"))
            startswith(f, fid * "_") && f != basename(dst) && rm(joinpath(out, "snmr", f))
        end
        cp(mf, dst; force = true)
        nc = col(i, "noise_coil")
        kind = occursin(r"_noemi\.mat$"i, target) ? "uncancelled" : "cancelled"
        kind == "cancelled" && numstr(nc) == "0" &&
            println("  $fid: note -- noise_coil = 0 in the sheet, but a cancelled file was asked for and exists")
        length(cand) > 1 && println("  $fid: $(length(cand)) folders; used $folder")
        push!(rows, [fid, numstr(col(i, "easting")), numstr(col(i, "northing")), numstr(col(i, "zone")),
                     numstr(col(i, "azimuth")), numstr(col(i, "bo_inc_angle_deg")), numstr(col(i, "declination")),
                     numstr(col(i, "bo_dec_angle_deg")), numstr(col(i, "coil_diameter")),
                     numstr(col(i, "detect_coil")), numstr(nc), col(i, "pulse_sequence"),
                     numstr(col(i, "pulse_width")), numstr(col(i, "year")),
                     folder, joinpath(folder, "Processed", basename(mf)), sheetf, kind])
        @printf("%-10s %-45s %s%s\n", fid, target, kind, target == sheetf ? "  (= sheet)" : "")
    end
    isempty(rows) && error("no sites written")
    ids = first.(rows)
    length(unique(ids)) == length(ids) || error("duplicate Field_ID in the sheet")
    q(s) = occursin(r"[,\"]", s) ? "\"" * replace(s, "\"" => "\"\"") * "\"" : s
    open(joinpath(out, "snmr_metadata.csv"), "w") do io
        println(io, join(vcat(need[[1; 3:end]], ["site_folder", "src_mat", "sheet_mat", "emi"]), ","))
        foreach(r -> println(io, join(q.(r), ",")), rows)
    end
    isempty(skipped) || println("skipped: ", join(skipped, ", "))
    println("wrote $(length(rows)) site(s), --emi $emi -> $(joinpath(out, "snmr_metadata.csv"))")
end

main(ARGS)
