#!/usr/bin/env bash
# make_paper_pages.sh -- rebuild the four paper report pages.
#
# WHY THIS EXISTS. tools/README_report.md carried the four commands as
#
#   julia --project=. tools/make_report.jl --col 3P --name "Test one" --out ...
#
# and --col does NOT select the inputs. make_report.jl says so in its own
# comment -- "Only --gatedir uses it" -- and EIGHT other flags default to 3P:
# --aem, --snmr, --truth, --config, --gate, --sens, --smooth, --smrdata, plus
# --top and --base. So the documented command built a 2Sv2 page from the 3P
# ensembles, the 3P truth, the 3P petrophysics and the 3P window, labelled it
# "Test two, brackish", and exited 0. Four pages were regenerated that way on
# 1 Dec 2026 before the json provenance was compared against the committed
# pages and the substitution showed up.
#
# The flags here were recovered from the committed pages' own .json, which
# record aem_dirs, snmr_run, gate, pet and win. They are not reconstructed
# from memory.
#
#   ./tools/make_paper_pages.sh            all four
#   ./tools/make_paper_pages.sh 2Sv2       one
#
# The inputs live under data/ and gate_check/results/, both gitignored, so
# this runs where the workflow has been run and nowhere else.
set -u

cd "$(dirname "$0")/.."
ROOT=$(pwd)

# THREE FOLDERS, merged. read_uniform_many keeps the LOWER chi2 per node, so a
# later folder wins only by fitting better. The gate of record
# (overnight_20261124-221707) is never written to.
#
# reprice_20261202 holds the nine nodes that had been priced on ONE lambda^2
# rung of four by a --lam2min run, re-solved down the whole ladder. EIGHT OF
# THE NINE FLIP from REJECT to admissible, by 9.1 to 16.5 chi2; the ninth
# misses by 0.26. Without this folder the pages put four upper band edges too
# low, which overstates how well the AEM pins conductance in the window. See
# that folder's PROVENANCE.md for the node-by-node table.
GATEDIR="gate_check/results/overnight_20261124-221707/validated,gate_check/results/smoothedge_20261125-064415,gate_check/results/reprice_20261202"

# SHARED, not per-column, and passed explicitly for that reason: only
# sensdepth_2P and sensdepth_3P exist, and all four committed pages recorded
# the same sensitivity depth, 84.606 m at frac 0.01. Naming it here keeps it a
# visible choice rather than a 3P default that happens to be right.
SENS="gate_check/results/sensdepth_3P.jld2"

# col | name | aem run tag | snmr pooled run | window top | window base
# THE NAMES ARE THE COMMITTED PAGES' OWN colname, verbatim. They were first
# copied out of tools/README_report.md's command block, which had them WRONG on
# two of four: it called 2Pv2 "Test one, brackish" and 3S "Test two", swapping
# the test numbers. docs/columns.md owns the convention -- 3* is test one, the
# unconfined Loxton-Parilla sands; 2* is test two, the confined pair; 3S and 2S
# are the SALINE CONTROLS of 3P and 2P, sharing their parent's clay, porosity
# and water content bit for bit and differing only in pore-water conductivity.
# So 3S is test one's control, not test two.
#
# This is the second time these labels have been swapped in this project; the
# first was 13 Oct 2026. make_report.jl now refuses a name whose test number
# contradicts the column tag, so a third time fails loudly.
COLUMNS=(
  "3P|Test one|m4c1|3PT_pooled_20261118-145749|7.5|23.5"
  "2Pv2|Test two, uniform-window gate|m4c5|2Pv2T_pooled_20261122-171425|17.5|33.5"
  "3S|Test one saline control (3S), uniform-window gate|m4c3|3ST_pooled_20261118-121816|7.5|23.5"
  "2Sv2|Test two v2 brackish (2Sv2), uniform-window gate|m4c6|2Sv2T_pooled_20261122-180650|17.5|33.5"
)

want=${1:-}
rc=0
for spec in "${COLUMNS[@]}"; do
  IFS='|' read -r col name tag pooled top base <<<"$spec"
  [ -n "$want" ] && [ "$want" != "$col" ] && continue

  aem="data/aem${col}_${tag}e1,data/aem${col}_${tag}e2,data/aem${col}_${tag}e3,data/aem${col}_${tag}e4"
  snmr="data/stage2/${pooled}/cond_C2_typical${col}T.jld2"
  truth="data/truth_murray${col}.jld2"
  cfg="configs/synth_${col}.toml"
  smrdata="data/smr_data_murray${col}T.jld2"
  out="figures/report_${col}_uniform.html"

  # Refuse rather than substitute: every one of these has a 3P default, and a
  # missing file is what silently produced a 3P page under a 2Sv2 label.
  missing=""
  for f in $truth $cfg $smrdata $snmr; do
    [ -e "$ROOT/$f" ] || missing="$missing $f"
  done
  IFS=','; for d in $aem; do [ -d "$ROOT/$d" ] || missing="$missing $d"; done; unset IFS
  if [ -n "$missing" ]; then
    printf '%-6s SKIPPED, missing:%s\n' "$col" "$missing"
    rc=1
    continue
  fi

  printf '%-6s building ... ' "$col"
  if julia --project=. tools/make_report.jl \
        --col "$col" --name "$name" --force \
        --aem "$aem" --snmr "$snmr" --truth "$truth" --config "$cfg" \
        --smrdata "$smrdata" --gatedir "$GATEDIR" --sens "$SENS" \
        --top "$top" --base "$base" \
        --out "$out" > "logs/page_${col}.log" 2>&1; then
    printf 'ok  %s KB\n' "$(( $(stat -c%s "$out") / 1024 ))"
  else
    printf 'FAILED, see logs/page_%s.log\n' "$col"
    rc=1
  fi
done
exit $rc
