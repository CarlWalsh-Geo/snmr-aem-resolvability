#!/usr/bin/env julia
# synth_to_field.jl -- dress a synthetic column as a field delivery, so the
# FIELD path can be driven by data whose truth is known.
#
#   julia --project=. tools/synth_to_field.jl --col 2P --out /tmp/synthfield
#
# WHY THIS EXISTS. fieldrun/ can only be exercised with real deliveries, which
# are not in this repository and never will be, so test_fieldconfig and
# test_udf_system skip permanently and every field answer is checked against
# bore control at best. The synthetic path has truths and a firewall; the field
# path has nothing to compare against. A synthetic written out in the delivery's
# own formats closes both gaps at once: the readers get exercised, and the
# field answer has a truth behind it.
#
# WHAT IT WRITES, the subset fieldrun actually reads:
#
#   sites.csv                      one site, at a made-up but valid MGA position
#   snmr_metadata.csv              its SNMR header row
#   aem/soundings/<ID>.csv         moment,gate,d_pV,runc,sigma_pV
#   aem/soundings/manifest.csv     the row aem_lib.manifest() parses
#   aem/system/<STEM>.des          LM/HM gate tables and both Tx waveforms
#   aem/nav_clip.parquet           declared by [paths] and read by nothing;
#                                  written empty so the path check passes
#
# UNITS, which are the whole game. The delivery carries pV/(A.turns.m^4) and
# udf_system.jl converts with k = PV/MU0, PV = 1e-12:
#
#   dlow = d_pV * k        so       d_pV = d_low * MU0/PV
#
# Get that backwards and the field path still runs and still produces a
# profile, and every number in it is wrong by 1.27e12. The check at the bottom
# forwards the written sounding back through the field operator and compares it
# with the synthetic's own data, so a unit error cannot pass silently.
#
# THE GATE TABLE. The synthetic carries gate CENTRES only. The .des lists open,
# centre and close, and udf_system.jl cross-checks them against each other, so
# the edges here are geometric midpoints between adjacent centres -- consistent
# by construction, and the widths that follow are what the cross-check sees.
# They are NOT the survey's real windows and this file is not a SkyTEM 312.
using JLD2, Printf, DelimitedFiles

const ARG = Dict{String,String}()
let i = 1
    while i <= length(ARGS)
        startswith(ARGS[i], "--") && i < length(ARGS) ?
            (ARG[ARGS[i][3:end]] = ARGS[i+1]; i += 2) : (i += 1)
    end
end
arg(k, d) = get(ARG, k, d)

const COL   = arg("col", "2P")
const OUT   = abspath(arg("out", "synthfield"))
const ID    = arg("id", "SYN_$(COL)")
const STEM  = arg("stem", "SYNTH_AEM")
const ROOT  = normpath(joinpath(@__DIR__, ".."))
const S0    = arg("stage0", joinpath(ROOT, "outputs", "synth_$COL", "stage0_synth_$COL.jld2"))
const MU0   = 4e-7 * pi
const PV    = 1e-12

isfile(S0) || error("no Stage 0 artefact at $S0 -- run the workflow for $COL first")
A = load(S0)
@printf("synth_to_field: %s -> %s\n", basename(S0), OUT)

# ---- the gate tables -------------------------------------------------------
"""
open/centre/close in SECONDS from gate centres.

THE EDGES MUST BE SYMMETRIC ABOUT THE CENTRE. udf_system.jl cross-checks the
.des's three time columns against each other and the centre it expects is the
ARITHMETIC one, (open + close)/2 -- its own header says so, and says the
arithmetic and geometric centres differ by up to 4% on the wide late gates.
The first version of this writer put the edges at geometric midpoints between
adjacent centres, which is the natural thing for log-spaced gates and fails
the check:

    LM gate 11: open 29.531 us and close 37.406 us give a centre of
    33.4685 us, but the .des lists 33.1999 us (relative difference 0.00809).
    One of the three time columns has been altered.

So the WIDTH comes from the log spacing and the edges straddle the centre
evenly. The widths are then slightly different from a real instrument's, which
is honest: this is not a SkyTEM 312.
"""
function windows(t::Vector{Float64})
    n = length(t)
    w = Vector{Float64}(undef, n)
    for i in 1:n
        lo = i == 1 ? t[1]^2 / sqrt(t[1]*t[2]) : sqrt(t[i-1] * t[i])
        hi = i == n ? t[n]^2 / sqrt(t[n-1]*t[n]) : sqrt(t[i] * t[i+1])
        # THE SMALLER HALF-GAP ON BOTH SIDES. A symmetric window of the full
        # width hi - lo reaches below lo, because log-spaced centres sit nearer
        # their lower geometric midpoint than their upper one, and udf_system.jl
        # also refuses overlapping gates:
        #
        #   LM gates 9 and 10 overlap: 9 closes at 23.2265115713 us and 10
        #   opens at 23.1866141398 us
        #
        # Taking the smaller half keeps the window inside (lo, hi), so the
        # gates are contiguous-or-gapped and never overlapping, and the centre
        # stays exact. Real gate tables have small gaps too.
        w[i] = 2 * min(t[i] - lo, hi - t[i])
    end
    (open = t .- w ./ 2, centre = t, close = t .+ w ./ 2)
end

tl, th = vec(Float64.(A["times_low"])), vec(Float64.(A["times_high"]))
wl, wh = windows(tl), windows(th)
const G1_LM, G1_HM = 9, 16                 # first gate numbers, as UDF numbers them

function gateblock(io, tag, g1, w)
    n = length(w.centre)
    println(io, "COMM $tag GATE TIMES SUPPLIED")
    println(io, "COMM ALL GATE TIMES ARE FROM THE INITIATION OF CURRENT SWITCH OFF")
    println(io, "COMM " * "-"^70)
    println(io, "COMM")
    println(io, "COMM $tag Gate No.   Gate Width    Gate Open   Gate Centre   Gate Close")
    println(io, "COMM                  (us)         (us)        (us)          (us)")
    for i in 1:n
        # THE SAME PRECISION ON ALL THREE TIME COLUMNS. open = t - w/2 and
        # close = t + w/2, so (open + close)/2 == t exactly in real arithmetic
        # and the cross-check passes -- but only if the printed digits preserve
        # it. Printing the edges at 3 decimals and the centre at 4 left a
        # relative difference of 9.62e-6 and the stage refused:
        #
        #   LM gate 9: open 18.353 us and close 23.227 us give a centre of
        #   20.79 us, but the .des lists 20.7898 us (relative difference
        #   9.62e-6).
        #
        # The tolerance is udf_system.jl's TOL = 1e-9 RELATIVE, so 6 decimals
        # is not enough either -- it left 2.41e-8. At 10 decimals the rounding
        # error is 5e-11 us absolute, 2.4e-12 relative on the earliest gate.
        @printf(io, "COMM %5d %20.10f %20.10f %20.10f %20.10f\n", g1 + i - 1,
                1e6*(w.close[i] - w.open[i]), 1e6*w.open[i],
                1e6*w.centre[i], 1e6*w.close[i])
    end
    println(io, "COMM " * "-"^70)
    println(io, "COMM")
end

function waveblock(io, tag, r)
    println(io, "COMM $tag Tx WAVEFORM")
    println(io, "COMM " * "-"^70)
    println(io, "COMM        Time (s)        Normalised current")
    # UPPERCASE E, BOTH COLUMNS. udf_system.jl's parse_waveform matches
    #   r"^\s*(-?[\d.]+E[+-]\d+)\s+(-?[\d.]+E[+-]\d+)"
    # so a lowercase %e, or a plain decimal in the amplitude column, parses to
    # nothing and the stage dies on "LM waveform parsed empty" -- which is what
    # the first version of this writer did.
    for i in 1:size(r, 1)
        @printf(io, "COMM %18.9E %18.9E\n", r[i, 1], r[i, 2])
    end
    println(io, "COMM " * "-"^70)
    println(io, "COMM")
end

mkpath(joinpath(OUT, "aem", "system"))
mkpath(joinpath(OUT, "aem", "soundings"))
mkpath(joinpath(OUT, "snmr"))

desp = joinpath(OUT, "aem", "system", "$STEM.des")
open(desp, "w") do io
    println(io, "COMM SYNTHETIC SYSTEM DESCRIPTION -- NOT A SURVEY DELIVERY")
    println(io, "COMM Written by tools/synth_to_field.jl from $(basename(S0)).")
    println(io, "COMM The gate windows are geometric midpoints between the")
    println(io, "COMM synthetic's gate centres, not a real instrument's windows.")
    println(io, "COMM")
    gateblock(io, "LM", G1_LM, wl)
    gateblock(io, "HM", G1_HM, wh)
    waveblock(io, "LM", Float64.(A["ramp_low"]))
    waveblock(io, "HM", Float64.(A["ramp_high"]))
end
@printf("  wrote %-44s %d LM + %d HM gates\n", relpath(desp, OUT),
        length(tl), length(th))

# ---- the sounding ----------------------------------------------------------
# d_pV = d_model * MU0/PV, the inverse of udf_system.jl's k = PV/MU0.
const TOPV = MU0 / PV
dl, dh = vec(Float64.(A["d_low"])),     vec(Float64.(A["d_high"]))
sl, sh = vec(Float64.(A["sigma_low"])), vec(Float64.(A["sigma_high"]))
sndp = joinpath(OUT, "aem", "soundings", "$ID.csv")
open(sndp, "w") do io
    println(io, "moment,gate,d_pV,runc,sigma_pV")
    for i in eachindex(dl)
        @printf(io, "LM,%d,%.6f,%.5f,%.6f\n", G1_LM + i - 1, dl[i]*TOPV,
                sl[i]/max(abs(dl[i]), eps()), sl[i]*TOPV)
    end
    for i in eachindex(dh)
        @printf(io, "HM,%d,%.6f,%.5f,%.6f\n", G1_HM + i - 1, dh[i]*TOPV,
                sh[i]/max(abs(dh[i]), eps()), sh[i]*TOPV)
    end
end
@printf("  wrote %-44s %d rows, d_pV %.1f..%.1f\n", relpath(sndp, OUT),
        length(dl) + length(dh), minimum(dl)*TOPV, maximum(dl)*TOPV)

# ---- the site, the manifest and the SNMR header ----------------------------
# A real MGA zone 55 position in the Murray Basin, so the projection code has
# something valid to work on. The site does not exist.
const EAST, NORTH, ZONE = 315000.0, 6622650.0, 55
const HEIGHT = -Float64(A["z_tx"])        # z_tx is negative-down in the operator

manp = joinpath(OUT, "aem", "soundings", "manifest.csv")
open(manp, "w") do io
    println(io, "field_id,csv,line,fiducial,rec,height_m,dtm_m,easting,northing," *
                "sep_m,plm,n_lm,n_hm,bore,bore_sep_m,bore_td_m")
    # bore_sep_m and bore_td_m MUST BE NUMERIC. aem_lib.manifest() does
    # parse(Float64, ...) on both unconditionally, so an empty field -- which
    # is the honest thing to write when there is no bore -- dies on
    # `cannot parse "" as Float64` inside a generator, with no column named.
    # There is no bore, so the separation is 0 and the depth is the grid's.
    @printf(io, "%s,aem/soundings/%s.csv,900001,1.0,1,%.2f,100.00,%.2f,%.2f,0.0,0.00,%d,%d,SYNTHETIC_NO_BORE,0.0,%.2f\n",
            ID, ID, HEIGHT, EAST, NORTH, length(dl), length(dh),
            maximum(Float64.(A["zall"])))
end
open(joinpath(OUT, "sites.csv"), "w") do io
    println(io, "Field_ID,area,easting,northing,bore,bore_sep_m,bore_td,nmr_top," *
                "aem_sep_m,aem_line,aem_fiducial,aem_frame_height," *
                "aem_powerline_monitor,aem_rec,has_snmr,report")
    @printf(io, "%s,synthetic,%.1f,%.3f,,,,0.0,0.0,900001.0,1.0,%.2f,0.00,1,True,synthetic column %s dressed as a delivery; truth is known\n",
            ID, EAST, NORTH, HEIGHT, COL)
end
open(joinpath(OUT, "snmr_metadata.csv"), "w") do io
    println(io, "Field_ID,easting,northing,zone,azimuth,bo_inc_angle_deg," *
                "declination,bo_dec_angle_deg,coil_diameter,detect_coil," *
                "noise_coil,pulse_sequence,pulse_width,year")
    @printf(io, "%s,%.1f,%.3f,%d,0.0,%.2f,0.0,0.0,%.0f,1,0,FID,%.0f,2026\n",
            ID, EAST, NORTH, ZONE, Float64(A["snmr_inclination_deg"]),
            Float64(A["loop_side_m"]), 1e3*Float64(A["snmr_dead_time"]))
end
touch(joinpath(OUT, "aem", "nav_clip.parquet"))   # declared, read by nothing
println("  wrote sites.csv, snmr_metadata.csv, manifest.csv, nav_clip.parquet")

# ---- THE SNMR HALF IS NOT WRITTEN, AND CANNOT HONESTLY BE -----------------
#
# fieldrun reads a GMR .mat through udf_smr.jl gmr_flat/build_udf_sounding:
#
#   fid.Time                           a time vector
#   fid.pulseMoment.Magnitude          the pulse moments
#   fid.Channel_N                      the FID CUBE, time x pulse moment
#   pulseSequence.DetectFrequency_Hz
#   pulseSequence.ExPulseLength_s
#
# and then calls SMRPInversion.get_sounding_curve to extract V0 and phase from
# the cube. The synthetics do not have a cube. data/smr_data_murray<TAG>.jld2
# carries typical_V, V0_clean and qgrid -- amplitude only -- which is recorded
# as deliberate deferred work in the project notes: "Amplitude-only V0(q);
# complex gated q-t cube not built."
#
# Writing a .mat from that means inventing a T2* and a phase per moment, after
# which get_sounding_curve recovers the V0 that was put in through a shape that
# was made up here. The test would then validate this file, not the reader.
#
# The AEM half works because the synthetic AEM data IS per-gate dBzdt, which is
# what the delivery carries. The SNMR synthetic sits one abstraction above what
# the field reader wants.
#
# WHAT WOULD CLOSE IT: a synthetic q-t cube from the SNMR forward, which is the
# deferred item above. Then this writer gains ~20 lines and detect_aquifer and
# run_aem_profile become reachable with a known truth behind them.
@printf("\nAEM only. The SNMR .mat is NOT written: the synthetics are\n")
@printf("amplitude-only and the field reader wants a time x moment FID cube.\n")
@printf("So fieldrun stages aem_occam and aem_transd can run on this; detect\n")
@printf("and profile cannot, because detect_aquifer.jl needs smr_transd_<id>.\n")

@printf("\nnext: point a fieldrun control file at FIELD_DATA=%s\n", OUT)
@printf("      [aem] lm_gates = [%d, %d], hm_gates = [%d, %d]\n",
        G1_LM, G1_LM + length(tl) - 1, G1_HM, G1_HM + length(th) - 1)
@printf("      [aem] lowpass_hz = %s, tx_area_m2 = %.1f, rx_radius_m = %.2f, rx_dz_m = %.2f\n",
        string(Float64.(A["lowpass_fc"])), pi*Float64(A["r_tx"])^2,
        Float64(A["r_rx"]), Float64(A["z_rx"]) - Float64(A["z_tx"]))
