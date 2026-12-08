#!/bin/bash
# Regenerates every search result used in the manuscript (run from code/).
#   bash run_all.sh            all cases, one after another
#   bash run_all.sh base_lit y_fault ...   selected cases
# Each case is a full distance search (audit/search.py) followed by stochastic validation (audit/validate_fronts.py).
set -e
cd "$(dirname "$0")/audit"
run(){ # name KY R TARGET HOOKH scenario
  if [ "${1%%_*}" = base ]; then out=../corrected_results; else out=../sensitivity/$1; fi
  mkdir -p "$out"
  export OUTDIR=$out KY=$2 RREACT=$3 TARGET=$4 HOOKH=$5
  python3 search.py $6 > "$out/search_$6.log" 2>&1
  python3 validate_fronts.py $6 > "$out/validate_$6.log" 2>&1
  echo "done $1"
}
case_args(){
  case $1 in
    base_lit)         echo "0   10 0        1 lit";;        # Tables 1-3, Figs. 3 and 6, Sec. V-A
    base_q1)          echo "0   10 0        1 q1_abs_d7";;  # Sec. V-B, Stim noise anchor q = p
    base_q5)          echo "0   10 0        1 q5_abs_d7";;  # Sec. V-B, Stim noise anchor q = 5p
    base_p4)          echo "0   10 0        1 p4";;         # Sec. V-B, p = 1e-4 (target 7.3e-14)
    y_fault)          echo "2.5 10 0        1 lit";;        # Sec. V-B, in-place Y-readout fault
    y_fault_R20)      echo "2.5 20 0        1 lit";;        # Sec. V-B, twice slower decoding
    y_fault_margin20) echo "2.5 10 4.24e-11 1 lit";;        # Sec. V-B, 20% margin on the output-error target
    hook2)            echo "0   10 0        2 lit";;        # Sec. V-B, merge-ancilla rows of height 2 d_X2
    *) echo "unknown case $1" >&2; exit 1;;
  esac
}
cases=${@:-base_lit base_q1 base_q5 base_p4 y_fault y_fault_R20 y_fault_margin20 hook2}
for c in $cases; do run $c $(case_args $c); done
