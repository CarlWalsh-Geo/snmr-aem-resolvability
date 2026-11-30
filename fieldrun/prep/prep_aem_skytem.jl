# prep_aem_skytem.jl -- the nearest SkyTEM sounding to each SMR site, as fieldrun AEM inputs.
#
#   julia --project=. fieldrun/prep/prep_aem_skytem.jl --config <toml> --dat <file>
#         [--sites SMR_UD21,SMR_UD24]
#
# The SkyTEM counterpart of prep_aem_xcite.jl, written for the Upper Darling
# Floodplain delivery (UDF_AEM_Data.dat, 4.9 GB, 1.76 M records, read in one
# pass). It replaces udf_realdata/export_udf_soundings.py, which cut the
# two-site example but is not in this repository.
#
# Reads from the control file:
#   [paths] snmr_meta    the SMR sites (prep_smr_udf.jl's snmr_metadata.csv)
#   [paths] aem_system   stem of the .des; the .dfn is found beside it
#   [aem]   nominal_unc, lm_gates, hm_gates, max_sep_m, max_tilt_deg
# and writes:
#   [paths] aem_sounds/manifest.csv     one row per site, the columns aem_lib.jl's
#                                       manifest() reads, plus provenance
#   [paths] aem_sounds/<site>.csv       moment, gate, d_pV, runc, sigma_pV
#   [paths] sites                       Field_ID + the SMR <-> AEM pairing
#
# ONE SOUNDING PER SITE, as at Birrindudu: the nearest record within
# [aem] max_sep_m that passes QC -- every LM_Z and HM_Z gate present and
# positive, frame tilt sqrt(AngleX^2 + AngleY^2) <= [aem] max_tilt_deg.
#
# NOISE, AUS_10087_report.pdf p.33: "a nominal uncertainty of 3% was applied to
# each datum, as well as the calculated relative uncertainty as provided with
# the EM data", so sigma_i = |d_i| sqrt(nominal_unc^2 + RUNC_i^2), RUNC from
# the RUNC_LM_Z / RUNC_HM_Z columns. There is NO additive high-altitude floor
# in this delivery, so [aem] noise_calibration = "two_term" cannot be used on
# these soundings as they stand.
#
# Units pV/(A.turns.m^4), as delivered. Z components only.

using TOML, Printf, DelimitedFiles

const FIELDRUN = normpath(joinpath(@__DIR__, ".."))

function parse_args(a)
    d = Dict{String,String}(); i = 1
    while i <= length(a)
        startswith(a[i], "--") && i < length(a) || error("usage: --config <toml> --dat <file> [--sites A,B]")
        d[a[i][3:end]] = a[i+1]; i += 2
    end
    haskey(d, "config") && haskey(d, "dat") || error("usage: --config <toml> --dat <file> [--sites A,B]")
    d
end

resolve(p) = isabspath(p) ? p : normpath(joinpath(FIELDRUN, p))

"Field positions from the .dfn: name => (first column, width). `18F15.5` is 18 columns."
function dfn_layout(dfn)
    lay = Dict{String,Tuple{Int,Int}}(); col = 1
    for l in readlines(dfn)
        m = match(r"^DEFN\s+\d+\s+ST=RECD,RT=;([A-Za-z0-9_]+):(\d*)[A-Z]", l)
        m === nothing && continue
        n = isempty(m[2]) ? 1 : parse(Int, m[2])
        lay[m[1]] = (col, n); col += n
    end
    isempty(lay) && error("$dfn: no field definitions parsed")
    lay, col - 1
end

function find_dfn(stem)
    d, b = dirname(stem), basename(stem)
    c = filter(f -> startswith(f, b) && endswith(lowercase(f), ".dfn"), readdir(d))
    length(c) == 1 || error("expected one .dfn beside $stem, found $(length(c)): $c")
    joinpath(d, only(c))
end

# ---- UTM zone change (GRS80; Krüger series to n^4, Karney 2011: sub-mm here).
# The UDF sheet gives each site in its NATIVE zone -- 12 of the 2023 sites
# (UD09, UD35-UD47) are in zone 54 -- while the AEM delivery is all zone 55
# (EPSG 7855). Sites are moved into the AEM's zone for the pairing only; the
# metadata keeps the sheet's values. The GDA94/GDA2020 difference (~1.8 m) is
# ignored, as it is against a 200 m pairing radius.
const _A, _F = 6378137.0, 1 / 298.257222101
const _N = _F / (2 - _F); const _E = sqrt(_F * (2 - _F))
const _AR = _A / (1 + _N) * (1 + _N^2 / 4 + _N^4 / 64)
const _AL = (_N/2 - 2/3*_N^2 + 5/16*_N^3 + 41/180*_N^4, 13/48*_N^2 - 3/5*_N^3 + 557/1440*_N^4,
             61/240*_N^3 - 103/140*_N^4, 49561/161280*_N^4)
const _BE = (_N/2 - 2/3*_N^2 + 37/96*_N^3 - 1/360*_N^4, 1/48*_N^2 + 1/15*_N^3 - 437/1440*_N^4,
             17/480*_N^3 - 37/840*_N^4, 4397/161280*_N^4)
const _DE = (2*_N - 2/3*_N^2 - 2*_N^3 + 116/45*_N^4, 7/3*_N^2 - 8/5*_N^3 - 227/45*_N^4,
             56/15*_N^3 - 136/35*_N^4, 4279/630*_N^4)
cm(z) = deg2rad(6z - 183)

"Southern-hemisphere UTM (E, N) in zone z -> (lat, lon) radians."
function utm_inv(E, N, z)
    ξ = (N - 1e7) / (0.9996 * _AR); η = (E - 5e5) / (0.9996 * _AR)
    ξp = ξ - sum(_BE[j] * sin(2j * ξ) * cosh(2j * η) for j in 1:4)
    ηp = η - sum(_BE[j] * cos(2j * ξ) * sinh(2j * η) for j in 1:4)
    χ = asin(sin(ξp) / cosh(ηp))
    (χ + sum(_DE[j] * sin(2j * χ) for j in 1:4), cm(z) + atan(sinh(ηp), cos(ξp)))
end

"(lat, lon) radians -> southern-hemisphere UTM (E, N) in zone z."
function utm_fwd(φ, λ, z)
    dλ = λ - cm(z)
    t = sinh(atanh(sin(φ)) - _E * atanh(_E * sin(φ)))
    ξp = atan(t, cos(dλ)); ηp = atanh(sin(dλ) / sqrt(1 + t^2))
    ξ = ξp + sum(_AL[j] * sin(2j * ξp) * cosh(2j * ηp) for j in 1:4)
    η = ηp + sum(_AL[j] * cos(2j * ξp) * sinh(2j * ηp) for j in 1:4)
    (5e5 + 0.9996 * _AR * η, 1e7 + 0.9996 * _AR * ξ)
end

rezone(E, N, zfrom, zto) = zfrom == zto ? (E, N) : utm_fwd(utm_inv(E, N, zfrom)..., zto)

"The AEM's UTM zone, from the .dfn's Easting EPSGCODE (GDA2020 7849-7856, GDA94 28349-28356)."
function dfn_zone(dfn)
    for l in readlines(dfn)
        m = match(r";Easting:.*EPSGCODE=(\d+)", l)
        m === nothing && continue
        c = parse(Int, m[1])
        (7849 <= c <= 7856 || 28349 <= c <= 28356) || error("$dfn: Easting EPSG $c is not a GDA UTM zone")
        return c % 100
    end
    error("$dfn: no EPSGCODE on the Easting field")
end

function read_sites(meta, want)
    raw, hdr = readdlm(meta, ',', String; header = true)
    ci = Dict(strip(h) => i for (i, h) in enumerate(vec(hdr)))
    S = [(id = raw[i, ci["Field_ID"]], e = parse(Float64, raw[i, ci["easting"]]),
          n = parse(Float64, raw[i, ci["northing"]]), zone = parse(Int, raw[i, ci["zone"]]))
         for i in axes(raw, 1)]
    want === nothing ? S : filter(s -> s.id in want, S)
end

function main(args)
    A = parse_args(args)
    C = TOML.parsefile(A["config"]); P = C["paths"]; AE = C["aem"]
    get(AE, "system", "skytem") == "skytem" || error("$(A["config"]): [aem] system is not \"skytem\"")
    stem = resolve(P["aem_system"])
    lay, ncol = dfn_layout(find_dfn(stem))
    col(k) = (haskey(lay, k) || error(".dfn has no field $k"); lay[k][1])
    iL, iF, iFl, iD = col("Line"), col("Fiducial"), col("Flight"), col("Date_Local")
    iE, iN, iH, iG = col("Easting"), col("Northing"), col("Frame_Height"), col("DTM_AHD")
    iAx, iAy, iPLM = col("AngleX"), col("AngleY"), col("Powerline_Monitor")
    l0, nl = lay["LM_Z"]; h0, nh = lay["HM_Z"]
    rl0, _ = lay["RUNC_LM_Z"]; rh0, _ = lay["RUNC_HM_Z"]
    lmg = collect(AE["lm_gates"][1]:AE["lm_gates"][2]); hmg = collect(AE["hm_gates"][1]:AE["hm_gates"][2])
    length(lmg) == nl || error("LM_Z has $nl gates, [aem] lm_gates $(AE["lm_gates"]) is $(length(lmg))")
    length(hmg) == nh || error("HM_Z has $nh gates, [aem] hm_gates $(AE["hm_gates"]) is $(length(hmg))")
    mult = Float64(AE["nominal_unc"])
    maxsep = Float64(AE["max_sep_m"]); maxtilt = Float64(get(AE, "max_tilt_deg", 10.0))

    want = haskey(A, "sites") ? String.(split(A["sites"], ',')) : nothing
    sites = read_sites(resolve(P["snmr_meta"]), want)
    isempty(sites) && error("no sites selected")
    zA = dfn_zone(find_dfn(stem))
    moved = filter(s -> s.zone != zA, sites)
    sites = [s.zone == zA ? s : (r = rezone(s.e, s.n, s.zone, zA); (id = s.id, e = r[1], n = r[2], zone = zA))
             for s in sites]
    isempty(moved) || println("$(length(moved)) site(s) moved from zone(s) $(join(unique(s.zone for s in moved), ",")) ",
                              "to the AEM's zone $zA: ", join(getfield.(moved, :id), ", "))
    @printf("%d site(s); %s: %d fields, LM_Z at %d (%d gates), HM_Z at %d (%d); max sep %.0f m, max tilt %.0f deg\n",
            length(sites), basename(find_dfn(stem)), ncol, l0, nl, h0, nh, maxsep, maxtilt)

    R2 = maxsep^2
    best = Dict(s.id => (Inf, String[], 0) for s in sites)
    perline = Dict(s.id => Dict{Int,Tuple{Float64,Float64}}() for s in sites)
    nnear = Dict(s.id => 0 for s in sites); ntilt = Dict(s.id => 0 for s in sites)
    nbad = Dict(s.id => 0 for s in sites)
    f = A["dat"]; t0 = time(); nrec = 0
    open(f) do io
        for l in eachline(io)
            nrec += 1
            h = split(l; limit = max(iE, iN) + 1)
            e = parse(Float64, h[iE]); n = parse(Float64, h[iN])
            any(s -> (e - s.e)^2 + (n - s.n)^2 <= R2, sites) || continue
            fs = split(l)
            length(fs) == ncol || error("record $nrec has $(length(fs)) fields, the .dfn says $ncol")
            for s in sites
                d2 = (e - s.e)^2 + (n - s.n)^2
                d2 <= R2 || continue
                nnear[s.id] += 1
                z = parse.(Float64, vcat(fs[l0:l0+nl-1], fs[h0:h0+nh-1]))
                all(x -> isfinite(x) && x > 0, z) || (nbad[s.id] += 1; continue)
                hypot(parse(Float64, fs[iAx]), parse(Float64, fs[iAy])) > maxtilt && (ntilt[s.id] += 1; continue)
                d = sqrt(d2); ln = parse(Int, fs[iL])
                (!haskey(perline[s.id], ln) || d < perline[s.id][ln][1]) &&
                    (perline[s.id][ln] = (d, parse(Float64, fs[iF])))
                d < best[s.id][1] && (best[s.id] = (d, String.(fs), nrec))
            end
        end
    end
    @printf("  %s: %d records in %.1f min\n", basename(f), nrec, (time() - t0) / 60)

    snd = resolve(P["aem_sounds"]); mkpath(snd)
    mrows = String[]; srows = String[]; unpaired = String[]
    for s in sites
        d, fs, rec = best[s.id]
        @printf("%-10s %d records within %.0f m (%d tilted > %.0f deg, %d with missing or non-positive gates)\n",
                s.id, nnear[s.id], maxsep, ntilt[s.id], maxtilt, nbad[s.id])
        if !isfinite(d)
            push!(unpaired, s.id); continue
        end
        for (ln, (dl, fid)) in sort(collect(perline[s.id]), by = x -> x[2][1])
            @printf("    line %d: nearest %.0f m (fiducial %.1f)%s\n", ln, dl, fid, dl == d ? "  <- used" : "")
        end
        pf(i) = parse(Float64, fs[i])
        open(joinpath(snd, "$(s.id).csv"), "w") do io
            println(io, "moment,gate,d_pV,runc,sigma_pV")
            for (tag, z0, r0, gs) in (("LM", l0, rl0, lmg), ("HM", h0, rh0, hmg)), k in eachindex(gs)
                dv, ru = pf(z0 + k - 1), pf(r0 + k - 1)
                println(io, tag, ",", gs[k], ",", fs[z0 + k - 1], ",", fs[r0 + k - 1], ",",
                        abs(dv) * sqrt(mult^2 + ru^2))
            end
        end
        tilt = hypot(pf(iAx), pf(iAy))
        push!(mrows, join([s.id, "$(s.id).csv", fs[iL], fs[iF], string(rec), fs[iH], fs[iG],
                           fs[iE], fs[iN], @sprintf("%.1f", d), fs[iPLM], string(nl), string(nh),
                           "none", "NaN", "NaN", @sprintf("%.2f", tilt), fs[iFl], fs[iD], basename(f)], ","))
        push!(srows, join([s.id, @sprintf("%.2f", s.e), @sprintf("%.2f", s.n), s.zone, @sprintf("%.1f", d), fs[iL], fs[iF], fs[iH],
                           string(rec), fs[iPLM], basename(f)], ","))
        @printf("    used: line %s fiducial %s, %.1f m, frame height %s m, tilt %.1f deg, PLM %s, record %d\n",
                fs[iL], fs[iF], d, fs[iH], tilt, fs[iPLM], rec)
    end
    isempty(mrows) && error("no site has a usable sounding")
    open(joinpath(snd, "manifest.csv"), "w") do io
        println(io, "field_id,csv,line,fiducial,rec,height_m,dtm_m,easting,northing,sep_m,plm,n_lm,n_hm," *
                    "bore,bore_sep_m,bore_td_m,tilt_deg,flight,date,source")
        foreach(r -> println(io, r), mrows)
    end
    sf = resolve(P["sites"]); mkpath(dirname(sf))
    open(sf, "w") do io
        # easting/northing/zone here are in the AEM's zone (the sheet's native
        # values stay in snmr_metadata.csv)
        println(io, "Field_ID,easting,northing,zone,aem_sep_m,aem_line,aem_fiducial,aem_frame_height,aem_rec,aem_powerline_monitor,aem_source")
        foreach(r -> println(io, r), srows)
    end
    isempty(unpaired) || println("UNPAIRED (no QC-passing sounding within $(maxsep) m, left out): ", join(unpaired, ", "))
    println("wrote $(length(mrows)) sounding(s) -> $snd, pairing -> $sf")
end

main(ARGS)
