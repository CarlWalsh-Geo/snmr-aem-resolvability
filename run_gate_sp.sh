#!/bin/bash
# Stage 4 gate as parallel single-process parts. See the MODES comment at the
# top of stages/stage4_gate_v2.jl.
#   run_gate_sp.sh <site config> <shared run dir> [extra args passed to every part]
# Starts the ML-II ladder and the four LAM_SET sweeps together; the two
# lambda-hat sweeps when the ladder is done; the two edges when the LAM_SET
# sweeps are done; assembles when everything has written. One log per part.
set -u
CFG=$1; RUNDIR=$2; shift 2; EXTRA=("$@")
cd "$(dirname "${BASH_SOURCE[0]}")"
LOG=$RUNDIR/logs; mkdir -p "$RUNDIR/parts" "$LOG"
export OPENBLAS_NUM_THREADS=1      # 65x65 systems; the forward model is the cost
G=(julia --project=. stages/stage4_gate_v2.jl --config "$CFG" --rundir "$RUNDIR" "${EXTRA[@]}")
part() { local name=$1; shift; "${G[@]}" "$@" > "$LOG/$name.log" 2>&1; }
t0=$(date +%s); say() { printf "  %-28s %s  +%dm\n" "$1" "$(date +%H:%M)" $(( ($(date +%s)-t0)/60 )); }
say "start"
part ladder --mode ladder & PL=$!
PS=()
for l2 in 0.01 0.1; do for d in fwd bwd; do
    part sweep_${l2}_$d --mode sweep --lambda2 $l2 --dir $d & PS+=($!)
done; done
wait $PL; say "ladder done"
PH=()
for d in fwd bwd; do part sweep_lhat_$d --mode sweep --lambda2 lhat --dir $d & PH+=($!); done
for p in "${PS[@]}"; do wait $p; done; say "LAM_SET sweeps done"
PE=()
for w in lower upper; do part edge_$w --mode edges --which $w & PE+=($!); done
for p in "${PH[@]}"; do wait $p; done; say "lambda-hat sweeps done"
for p in "${PE[@]}"; do wait $p; done; say "edges done"
bad=0
for f in "$LOG"/{ladder,sweep_*,edge_*}.log; do
    grep -q "^wrote " "$f" || { echo "  PART FAILED: $(basename "$f" .log)"; grep -E "ERROR|Error" "$f" | head -2 | sed 's/^/      /'; bad=1; }
done
[ $bad -eq 0 ] || { echo "not assembling"; exit 1; }
part assemble --mode assemble; rc=$?
say "assemble exit $rc"
tail -6 "$LOG/assemble.log"
exit $rc
